# Tests for stats/R/sensitivity.R (synthetic data only).
# Run from repo root: ../replicell-r/env/bin/Rscript --vanilla stats/tests/test_sensitivity.R

source("stats/R/score.R")
source("stats/R/model.R")
source("stats/R/sensitivity.R")

n_fail <- 0L
check <- function(name, cond) {
  if (isTRUE(cond)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}
expect_error <- function(name, expr, pattern) {
  msg <- tryCatch({ force(expr); NA_character_ }, error = function(e) conditionMessage(e))
  check(name, !is.na(msg) && grepl(pattern, msg))
}

G <- 300L
genes <- sprintf("ENSG%011d", seq_len(G))
pid <- sprintf("Q%02d", 1:34)

make_mapping <- function() {
  mt <- c(rep("exact", 66), rep("hgnc_previous", 4),
          rep("historical_gencode", 8), "absent_target")
  dir <- c(rep("up", 50), rep("down", 16), "up", rep("down", 3),
           rep("up", 7), "down", "up")
  sym <- sprintf("S%02d", 1:79)
  data.frame(source_symbol = sym, direction = dir, stable_ensg = genes[1:79],
             target_feature_name = ifelse(mt == "absent_target", "", sym),
             gencode_versions = "v38", match_type = mt,
             include_primary = ifelse(mt == "absent_target", "0", "1"),
             include_exact66 = ifelse(mt == "exact", "1", "0"),
             stringsAsFactors = FALSE)
}
make_donors <- function() {
  set.seed(21)
  data.frame(pseudonym = pid, diagnosis = rep(c("T2D", "ND"), each = 17),
             age = round(runif(34, 30, 70)), sex = rep(c("female", "male"), 17),
             chemistry = rep(c("v2", "v2", "v3"), length.out = 34),
             bmi_ev1 = runif(34, 20, 35), bmi_h5ad = runif(34, 20, 35),
             common_center = !(seq_len(34) %in% c(1, 2, 18, 19, 20)),
             stringsAsFactors = FALSE)
}
make_counts <- function(d, mp) {
  set.seed(8)
  x <- matrix(rpois(G * 34, 60), G, 34, dimnames = list(genes, pid))
  t2d <- d$diagnosis == "T2D"
  upg <- mp$stable_ensg[mp$direction == "up"]
  dng <- mp$stable_ensg[mp$direction == "down"]
  x[upg, t2d] <- x[upg, t2d] + rpois(length(upg) * 17, 40)
  x[dng, !t2d] <- x[dng, !t2d] + rpois(length(dng) * 17, 40)
  storage.mode(x) <- "double"
  x
}

# Independent oracle: normal equations and HC3 by hand.
oracle <- function(y, d, extra = NULL) {
  X <- cbind(1, d$diagnosis == "T2D", d$age - mean(d$age), d$sex == "male",
             d$chemistry == "v3", extra) * 1
  XtXi <- solve(crossprod(X))
  b <- XtXi %*% crossprod(X, y)
  e <- as.numeric(y - X %*% b)
  h <- rowSums((X %*% XtXi) * X)
  V <- XtXi %*% crossprod(X * (e / (1 - h))) %*% XtXi
  df <- nrow(X) - ncol(X)
  se <- sqrt(V[2, 2])
  c(estimate = b[2], se = se, df = df,
    p_value = 2 * pt(abs(b[2] / se), df, lower.tail = FALSE),
    ci_low = b[2] - qt(0.975, df) * se, ci_high = b[2] + qt(0.975, df) * se)
}
score_of <- function(x, up, down, arm = "both") {
  lc <- signature_logcpm(x)
  mu <- colMeans(lc[up, , drop = FALSE]); md <- colMeans(lc[down, , drop = FALSE])
  unname(switch(arm, both = mu - md, up = mu, down = md))
}
near <- function(row, ref) {
  got <- unlist(row[c("estimate", "se", "df", "p_value", "ci_low", "ci_high")])
  all(abs(got - ref) <= 1e-9 * pmax(1, abs(ref)))
}

d <- make_donors(); mp <- make_mapping(); x <- make_counts(d, mp)
up <- mp$stable_ensg[mp$include_primary == "1" & mp$direction == "up"]
dn <- mp$stable_ensg[mp$include_primary == "1" & mp$direction == "down"]
ex_up <- mp$stable_ensg[mp$include_exact66 == "1" & mp$direction == "up"]
ex_dn <- mp$stable_ensg[mp$include_exact66 == "1" & mp$direction == "down"]

res <- run_sensitivities(x, d, mp)

# --- shape ---------------------------------------------------------------
check("columns exact", identical(names(res), c("analysis", "status", "n_nd", "n_t2d",
      "estimate", "se", "df", "p_value", "ci_low", "ci_high", "conclusion")))
check("row names", identical(res$analysis, c("primary_check", "exact66", "bmi_ev1",
      "bmi_h5ad", "common_centers", "up_only", "down_only", rep("loo", 34))))
check("no identifiers in output", !any(vapply(pid, function(p)
  any(grepl(p, as.matrix(res), fixed = TRUE)), logical(1))) &&
  identical(rownames(res), as.character(seq_len(nrow(res)))))

# --- reference values ----------------------------------------------------
prim <- fit_signature(signature_score(x, up, dn), d)
r <- res[res$analysis == "primary_check", ]
check("primary_check equals fit_signature",
      identical(unname(unlist(r[c("estimate", "se", "p_value", "ci_low", "ci_high")])),
                c(prim$estimate, prim$se, prim$p_value, prim$ci_low, prim$ci_high)) &&
        r$df == 29 && r$conclusion == prim$conclusion && r$status == "ok")
check("primary oracle HC3", near(r, oracle(score_of(x, up, dn), d)))
check("exact66 oracle", near(res[res$analysis == "exact66", ], oracle(score_of(x, ex_up, ex_dn), d)))
r_b1 <- res[res$analysis == "bmi_ev1", ]
check("bmi_ev1 oracle df 28", near(r_b1, oracle(score_of(x, up, dn), d, d$bmi_ev1)) && r_b1$df == 28)
check("bmi_h5ad oracle", near(res[res$analysis == "bmi_h5ad", ],
                              oracle(score_of(x, up, dn), d, d$bmi_h5ad)))
cc <- d$common_center
r_cc <- res[res$analysis == "common_centers", ]
check("common_centers TMM recomputed + oracle",
      near(r_cc, oracle(score_of(x[, cc], up, dn), d[cc, ])) &&
        r_cc$n_nd + r_cc$n_t2d == sum(cc) && r_cc$df == sum(cc) - 5)
r_up <- res[res$analysis == "up_only", ]; r_dn <- res[res$analysis == "down_only", ]
check("up_only oracle", near(r_up, oracle(score_of(x, up, dn, "up"), d)))
check("down_only oracle", near(r_dn, oracle(score_of(x, up, dn, "down"), d)))

# --- direction -----------------------------------------------------------
check("primary supported", r$conclusion == "supported" && r$estimate > 0)
check("up_only positive (natural scale)", r_up$estimate > 0 && r_up$conclusion == "supported")
check("down_only negative (not flipped) -> supported",
      r_dn$estimate < 0 && r_dn$ci_high < 0 && r_dn$conclusion == "supported")

# down_only labels follow the down-arm direction; numbers are never flipped.
make_counts_dn <- function(d, mp, shift_t2d) {
  set.seed(9)
  x <- matrix(rpois(G * 34, 60), G, 34, dimnames = list(genes, pid))
  t2d <- d$diagnosis == "T2D"
  upg <- mp$stable_ensg[mp$direction == "up"]
  dng <- mp$stable_ensg[mp$direction == "down"]
  # Null fixture has no group effect at all (an up-arm shift alone would move
  # the down arm through library composition).
  if (shift_t2d) {
    x[upg, t2d] <- x[upg, t2d] + rpois(length(upg) * 17, 40)
    x[dng, t2d] <- x[dng, t2d] + rpois(length(dng) * 17, 60)
  }
  storage.mode(x) <- "double"
  x
}
x_pos <- make_counts_dn(d, mp, TRUE)
rp <- run_sensitivities(x_pos, d, mp)
rp_dn <- rp[rp$analysis == "down_only", ]
check("down_only positive -> opposite", rp_dn$estimate > 0 && rp_dn$ci_low > 0 &&
        rp_dn$conclusion == "opposite")
check("down_only positive numbers unflipped",
      near(rp_dn, oracle(score_of(x_pos, up, dn, "down"), d)))
check("up_only label unchanged with positive down",
      rp$conclusion[rp$analysis == "up_only"] == "supported")
x_null <- make_counts_dn(d, mp, FALSE)
rn <- run_sensitivities(x_null, d, mp)
rn_dn <- rn[rn$analysis == "down_only", ]
check("down_only null CI -> inconclusive", rn_dn$ci_low < 0 && rn_dn$ci_high > 0 &&
        rn_dn$conclusion == "inconclusive")
check("down_only null numbers unflipped",
      near(rn_dn, oracle(score_of(x_null, up, dn, "down"), d)))

# --- LOO -----------------------------------------------------------------
loo <- res[res$analysis == "loo", ]
check("34 loo rows, all ok, n=33, df=28", nrow(loo) == 34L && all(loo$status == "ok") &&
        all(loo$n_nd + loo$n_t2d == 33) && all(loo$df == 28))
check("loo sorted by estimate", !is.unsorted(loo$estimate))
ref_loo <- t(vapply(1:34, function(j) oracle(score_of(x[, -j], up, dn), d[-j, ]), numeric(6)))
ref_loo <- ref_loo[order(ref_loo[, "estimate"]), ]
got_loo <- as.matrix(loo[, c("estimate", "se", "df", "p_value", "ci_low", "ci_high")])
check("loo matches 34 recomputations (TMM per fold)",
      all(abs(got_loo - ref_loo) <= 1e-9 * pmax(1, abs(ref_loo))))
check("loo differs from non-recomputed TMM", {
  lc <- signature_logcpm(x); s <- colMeans(lc[up, ]) - colMeans(lc[dn, ])
  fixed <- sort(vapply(1:34, function(j) oracle(unname(s[-j]), d[-j, ])[1], 0))
  any(abs(fixed - loo$estimate) > 1e-12)
})

# --- alignment -----------------------------------------------------------
perm <- c(34:1)
res_p <- run_sensitivities(x, d[perm, ], mp)
check("donor row order irrelevant", isTRUE(all.equal(res_p, res, tolerance = 1e-12)))
xp <- x[, perm]
res_x <- run_sensitivities(xp, d, mp)
check("count column order irrelevant", isTRUE(all.equal(res_x[1:7, ], res[1:7, ], tolerance = 1e-10)))
d_bad <- d; d_bad$pseudonym[1] <- "Q99"
expect_error("pseudonym mismatch", run_sensitivities(x, d_bad, mp), "do not match")
msg <- tryCatch(run_sensitivities(x, d_bad, mp), error = conditionMessage)
check("error has no IDs", !grepl("Q99", msg) && !grepl("Q01", msg))
expect_error("duplicate pseudonym", {
  d2 <- d; d2$pseudonym[2] <- d2$pseudonym[1]; run_sensitivities(x, d2, mp) }, "unique")

# --- unavailable ---------------------------------------------------------
d_v2 <- d; d_v2$common_center <- d$chemistry == "v2"
r_v2 <- run_sensitivities(x, d_v2, mp)
rc <- r_v2[r_v2$analysis == "common_centers", ]
check("one-chemistry centres unavailable", rc$status == "unavailable" &&
        all(is.na(unlist(rc[c("estimate", "se", "df", "p_value", "ci_low", "ci_high",
                               "conclusion")]))) && rc$n_nd + rc$n_t2d == sum(d_v2$common_center))
check("other rows still ok", all(r_v2$status[r_v2$analysis != "common_centers"] == "ok"))
d_nd <- d; d_nd$common_center <- d$diagnosis == "ND"
check("one-group centres unavailable",
      run_sensitivities(x, d_nd, mp)$status[5] == "unavailable")
d_none <- d; d_none$common_center <- FALSE
check("no centres unavailable", run_sensitivities(x, d_none, mp)$status[5] == "unavailable")

# --- guards not weakened / invalid input --------------------------------
d16 <- d; d16$diagnosis[1] <- "ND"
expect_error("primary 17/17 guard kept", run_sensitivities(x, d16, mp), "17 T2D and 17 ND")
expect_error("non-finite bmi", { d2 <- d; d2$bmi_h5ad[3] <- NA; run_sensitivities(x, d2, mp) },
             "bmi_h5ad")
expect_error("common_center NA", { d2 <- d; d2$common_center[3] <- NA; run_sensitivities(x, d2, mp) },
             "common_center")
expect_error("missing bmi column", run_sensitivities(x, d[, names(d) != "bmi_ev1"], mp),
             "required columns")
expect_error("flags not '1'/'0'", { m2 <- mp; m2$include_exact66[1] <- "TRUE"
  run_sensitivities(x, d, m2) }, "flags")
expect_error("exact66 count", { m2 <- mp; m2$include_exact66[1] <- "0"
  run_sensitivities(x, d, m2) }, "exact66")
expect_error("mapping header", run_sensitivities(x, d, mp[, -4]), "manifest columns")
expect_error("mapped gene not in counts", run_sensitivities(x[-1, ], d, mp), "missing")
expect_error("duplicate ENSG", { m2 <- mp; m2$stable_ensg[2] <- m2$stable_ensg[1]
  run_sensitivities(x, d, m2) }, "duplicate")
expect_error("non-finite count not swallowed", { x2 <- x; x2[200, 3] <- -1
  run_sensitivities(x2, d, mp) }, "nonnegative")

if (n_fail > 0L) { cat(n_fail, "test(s) failed\n"); quit(save = "no", status = 1L) }
cat("all tests passed\n")

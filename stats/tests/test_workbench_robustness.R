# Run from repo root:
#   ../replicell-r/env/bin/Rscript --vanilla stats/tests/test_workbench_robustness.R
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")
Sys.unsetenv("WORKBENCH_NO_MAIN")

n_fail <- 0L
check <- function(name, ok) {
  if (isTRUE(ok)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}
near <- function(a, b, tol = 1e-9) isTRUE(all.equal(unname(a), unname(b),
                                                      tolerance = tol))
RS <- file.path(R.home("bin"), "Rscript")
SCRIPT <- normalizePath("stats/workbench.R")
root <- tempfile("wbrob"); dir.create(root)
HEADER <- "kind\tindex\tstatus\ta\tb\tc\td\te"

mk <- function(n_case = 6, n_ctrl = 6, g = 60, k = 0, effect = 0.8, seed = 1) {
  set.seed(seed)
  n <- n_case + n_ctrl
  grp <- rep(c("case", "control"), c(n_case, n_ctrl))
  m <- matrix(rpois(g * n, 80), g, n)
  cs <- grp == "case"
  m[1:5, cs] <- rpois(5 * sum(cs), 80 * 2^effect)
  m[, 2] <- m[, 2] * 3
  m[g, ] <- 0
  dimnames(m) <- list(sprintf("G%06d", seq_len(g)), sprintf("D%03d", seq_len(n)))
  cov <- matrix(round(rnorm(n * k), 4), n, k)
  list(m = m, grp = grp, cov = cov, up = rownames(m)[1:5], down = rownames(m)[6:10])
}

write_in <- function(x, dir = tempfile("in", tmpdir = root)) {
  dir.create(dir)
  write.table(data.frame(gene = rownames(x$m), x$m, check.names = FALSE),
              file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  dn <- data.frame(donor = colnames(x$m), group = x$grp)
  for (j in seq_len(ncol(x$cov))) dn[[paste0("cov", j)]] <- x$cov[, j]
  write.table(dn, file.path(dir, "donors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(gene = c(x$up, x$down),
                         direction = rep(c("up", "down"), c(length(x$up), length(x$down)))),
              file.path(dir, "signature.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  dir
}

run_cli <- function(dir, rob = TRUE) {
  out <- tempfile("o", tmpdir = root, fileext = ".tsv")
  rb <- tempfile("r", tmpdir = root, fileext = ".tsv")
  err <- tempfile(tmpdir = root)
  st <- system2(RS, c("--vanilla", shQuote(SCRIPT), shQuote(dir), shQuote(out),
                      if (rob) shQuote(rb)), stdout = FALSE, stderr = err)
  list(status = st, out = out, rb = rb, err = paste(readLines(err), collapse = "\n"))
}
read_rb <- function(p) read.delim(p, colClasses = "character", na.strings = "NA")

# Mean of the non-signature genes in each signature gene's expression bin, gene by gene.
o_control <- function(lc, up, down) {
  lev <- rowMeans(lc); n <- length(lev); bins <- max(1, min(20, floor(n / 50)))
  other <- !rownames(lc) %in% c(up, down)
  repeat {
    bin <- ceiling(rank(lev, ties.method = "first") * bins / n)
    ok <- all(sapply(bin[!other], function(b) sum(other & bin == b)) >= 10)
    if (ok || bins == 1) break
    bins <- floor(bins / 2)
  }
  arm <- function(g) rowMeans(sapply(match(g, rownames(lc)), function(i)
    colMeans(lc[other & bin == bin[i], , drop = FALSE])))
  arm(up) - arm(down)
}
# Bell-McCaffrey df: the HC2 variance is the quadratic form y'By.
o_df <- function(X) {
  P <- X %*% solve(crossprod(X)); H <- P %*% t(X); M <- diag(nrow(X)) - H
  B <- M %*% diag(P[, 2]^2 / (1 - diag(H))) %*% M
  sum(diag(B))^2 / sum(diag(B %*% B))
}
# Independent oracle: DGEList TMM, CPM by hand, OLS + HC2 by hand.
o_score <- function(m, up, down) {
  keep <- rowSums(m) > 0
  y <- edgeR::normLibSizes(edgeR::DGEList(m[keep, ], lib.size = colSums(m)))
  eff <- y$samples$lib.size * y$samples$norm.factors
  pc <- 2 * eff / mean(eff)
  lc <- log2(t((t(m) + pc) / (eff + 2 * pc)) * 1e6)
  colMeans(lc[up, , drop = FALSE]) - colMeans(lc[down, , drop = FALSE]) -
    o_control(lc, up, down)
}
o_fit <- function(s, X) {
  XtXi <- solve(crossprod(X)); b <- XtXi %*% crossprod(X, s)
  e <- as.numeric(s - X %*% b); h <- rowSums((X %*% XtXi) * X)
  V <- XtXi %*% crossprod(X * (e / sqrt(1 - h))) %*% XtXi
  df <- o_df(X); q <- qt(0.975, df); se <- sqrt(V[2, 2])
  c(b[2], b[2] - q * se, b[2] + q * se)
}
o_design <- function(x) cbind(1, as.numeric(x$grp == "case"), x$cov)
o_planning <- function(X) {
  s <- sqrt(solve(crossprod(X))[2, 2]); df <- o_df(X); q <- qt(0.975, df)
  pw <- function(d) 1 - pt(q, df, d / s) + pt(-q, df, d / s)
  list(pw = pw, p = sapply(c(.2, .5, .8), pw))
}
o_loo <- function(x) {
  X <- o_design(x)
  sapply(seq_len(ncol(x$m)), function(i)
    o_fit(o_score(x$m[, -i], x$up, x$down), X[-i, , drop = FALSE])[1])
}
nums <- function(r, cols) as.numeric(unlist(r[cols]))

# 1. k = 0: no variants; primary file identical to two-argument mode.
x0 <- mk(); d0 <- write_in(x0)
r0 <- run_cli(d0); r0b <- run_cli(d0, rob = FALSE)
check("k0 success", r0$status == 0 && r0b$status == 0)
check("primary unchanged by sidecar",
      identical(readLines(r0$out), readLines(r0b$out)))
check("no sidecar in 2-arg mode", !file.exists(r0b$rb))
t0 <- read_rb(r0$rb)
check("exact sidecar header", readLines(r0$rb)[1] == HEADER)
check("k0 rows = loo + planning", identical(t0$kind, c("loo", "planning")))
lo <- o_loo(x0); pe <- as.numeric(read.delim(r0$out)$estimate)
l0 <- t0[t0$kind == "loo", ]
check("k0 loo complete", l0$status == "complete" && l0$a == "12" &&
        l0$b == "12" && as.integer(l0$c) == sum(sign(lo) * sign(pe) < 0))
check("k0 loo min/max oracle", near(nums(l0, c("d", "e")), range(lo)))
p0 <- t0[t0$kind == "planning", ]; op <- o_planning(o_design(x0))
check("planning powers oracle", near(nums(p0, c("b", "c", "d")), op$p))
check("planning mde80 gives 0.8", near(op$pw(as.numeric(p0$a)), 0.8, 1e-8))
check("planning e NA and index 0", is.na(p0$e) && p0$index == "0" && p0$status == "ok")
check("planning power monotone", all(diff(nums(p0, c("b", "c", "d"))) > 0))
check("17 significant digits",
      grepl("^[0-9.e+-]+$", strsplit(readLines(r0$rb)[3], "\t")[[1]][4]) &&
        nchar(gsub("[^0-9]", "", strsplit(readLines(r0$rb)[2], "\t")[[1]][7])) >= 15)
# Monte Carlo sanity of design-only power under homoskedastic Gaussian errors.
set.seed(9); X <- o_design(x0); s <- sqrt(solve(crossprod(X))[2, 2])
dfx <- nrow(X) - ncol(X); d <- as.numeric(p0$a)
sim <- mean(replicate(4000, {
  y <- X[, 2] * d + rnorm(nrow(X)); f <- lm.fit(X, y)
  abs(f$coefficients[2] / (sqrt(sum(f$residuals^2) / dfx) * s)) > qt(.975, dfx)
}))
check("simulated power near 0.8", abs(sim - 0.8) < 0.03)

# 2. k = 1: only unadjusted variant.
x1 <- mk(k = 1, seed = 2); r1 <- run_cli(write_in(x1)); t1 <- read_rb(r1$rb)
check("k1 rows", identical(t1$kind, c("unadjusted", "loo", "planning")))
s1 <- o_score(x1$m, x1$up, x1$down)
check("k1 unadjusted oracle", near(nums(t1[1, ], c("a", "b", "c")),
                                    o_fit(s1, o_design(x1)[, 1:2])))
check("k1 variant d,e NA", is.na(t1$d[1]) && is.na(t1$e[1]) && t1$index[1] == "0")
check("k1 loo oracle", near(nums(t1[2, ], c("d", "e")), range(o_loo(x1))))
check("k1 planning oracle", near(nums(t1[3, ], c("b", "c", "d")),
                                 o_planning(o_design(x1))$p))

# 3. k = 3: unadjusted + omit 1..3 in input order.
x3 <- mk(7, 8, k = 3, seed = 4); r3 <- run_cli(write_in(x3)); t3 <- read_rb(r3$rb)
check("k3 order", identical(t3$kind, c("unadjusted", rep("omit", 3), "loo", "planning")) &&
        identical(t3$index, c("0", "1", "2", "3", "0", "0")))
s3 <- o_score(x3$m, x3$up, x3$down); X3 <- o_design(x3)
for (j in 1:3)
  check(paste("k3 omit", j), near(nums(t3[j + 1, ], c("a", "b", "c")),
                                  o_fit(s3, X3[, -(2 + j)])))
check("k3 loo", t3$status[5] == "complete" && near(nums(t3[5, ], c("d", "e")), range(o_loo(x3))))

# 4. Unestimable variant: cov2 needs cov1 to be estimable? Use a case where
#    omitting cov1 leaves design fine, but unadjusted is fine too; instead make
#    cov1 = cov2 + case-dependent leverage via omission: a high-leverage point
#    absorbed only when cov2 is present.
xu <- mk(k = 2, seed = 5)
xu$cov[, 1] <- 0; xu$cov[1, 1] <- 1   # indicator of donor 1
xu$cov[, 2] <- xu$cov[, 1] + 0        # collinear -> primary rejected
ru <- run_cli(write_in(xu))
check("rank-deficient primary fails closed", ru$status != 0 &&
        !file.exists(ru$out) && !file.exists(ru$rb))
# Variant unestimable while primary ok: unit-level functions on a design
# where dropping a covariate yields a leverage-one row.
xv <- mk(k = 2, seed = 6); sv <- o_score(xv$m, xv$up, xv$down)
cv <- cbind(c(1, rep(0, 11)), c(1, rep(0, 11)) + rnorm(12, 0, 0.3))
vv <- wb_variants(unname(sv), as.numeric(xv$grp == "case"), cv)
check("variant unavailable has NA numbers",
      any(vapply(vv, function(v) v$status == "unavailable" &&
                   all(is.na(c(v$estimate, v$ci_low, v$ci_high))), TRUE)))
check("variant statuses valid",
      all(vapply(vv, function(v) v$status %in% c("ok", "unavailable"), TRUE)))
check("ok variants finite",
      all(vapply(vv, function(v) v$status != "ok" ||
                   all(is.finite(c(v$estimate, v$ci_low, v$ci_high))), TRUE)))

# 5. Partial LOO: 4 case vs 4 control with k = 1 -> df 5 full; each deletion
#    still df 4, arms >= 3: complete. Force partial with a covariate whose
#    deletion makes the design rank deficient (nonzero only for one donor
#    after deleting the other).
xp <- mk(4, 5, k = 1, seed = 7); xp$cov[, 1] <- c(1, 2, rep(0, 7))
rp <- run_cli(write_in(xp)); tp <- read_rb(rp$rb); lp <- tp[tp$kind == "loo", ]
check("partial loo status", rp$status == 0 && lp$status == "partial" &&
        as.integer(lp$c) <= as.integer(lp$b) && as.integer(lp$b) < 9)
# Pure unit check of 'unavailable' when every deletion fails: arms 4 but
# min arm 3 kept; force via df: n = 8, k = 3 -> LOO df 3 - 1 < 3 (unit level).
xn <- mk(4, 4, k = 3, seed = 8)
dn <- list(counts = xn$m, case = as.numeric(xn$grp == "case"), cov = xn$cov,
           up = xn$up, down = xn$down)
ln <- wb_loo(dn, 1)
check("loo unavailable", ln$status == "unavailable" && ln$valid == 0 &&
        ln$flips == 0 && is.na(ln$min) && is.na(ln$max) && ln$total == 8)

# 6. Flips: estimate near zero -> some deletions opposite sign.
xf <- mk(8, 8, effect = 0, seed = 11)
df_ <- list(counts = xf$m, case = as.numeric(xf$grp == "case"), cov = xf$cov,
            up = xf$up, down = xf$down)
lo_f <- o_loo(xf); pf <- wb_fit(df_)$estimate
lf <- wb_loo(df_, pf)
check("flips oracle", lf$flips == sum(sign(lo_f) * sign(pf) < 0))
lf2 <- wb_loo(df_, -pf)
check("flips relative to primary sign", lf2$flips == sum(sign(lo_f) * sign(-pf) < 0) &&
        lf$flips + lf2$flips == 16)

# 7. Budget skip: genes * n^2 > 6e7 (cheap via unit call with large g).
xb <- list(counts = matrix(1, 416668, 12), case = rep(0:1, 6), cov = matrix(0, 12, 0))
lb <- wb_loo(xb, 1)
check("budget skip", lb$status == "budget" && lb$total == 12 && lb$valid == 0 &&
        lb$flips == 0 && is.na(lb$min) && is.na(lb$max))
check("budget boundary inclusive", wb_loo(
  list(counts = matrix(1, 1, 1), case = 1, cov = matrix(0, 1, 0)), 1)$status != "budget")

# 8. CLI safety.
rx <- run_cli(d0); txt <- paste(readLines(rx$rb), collapse = "\n")
check("no raw IDs in sidecar", !grepl("D0|G0", txt))
check("no temp files", !any(grepl("^\\.wb", list.files(root, all.files = TRUE))))
same <- tempfile(tmpdir = root, fileext = ".tsv")
check("sidecar == output rejected",
      system2(RS, c("--vanilla", shQuote(SCRIPT), shQuote(d0), shQuote(same), shQuote(same)),
              stdout = FALSE, stderr = FALSE) != 0 && !file.exists(same))
other <- file.path(root, "sub"); dir.create(other)
check("sidecar other dir rejected",
      system2(RS, c("--vanilla", shQuote(SCRIPT), shQuote(d0),
                    shQuote(file.path(root, "p.tsv")), shQuote(file.path(other, "r.tsv"))),
              stdout = FALSE, stderr = FALSE) != 0 && !file.exists(file.path(root, "p.tsv")))
check("five args rejected",
      system2(RS, c("--vanilla", shQuote(SCRIPT), shQuote(d0), "a", "b", "c", "d"),
              stdout = FALSE, stderr = FALSE) != 0)

# 9. Canonical demo, pseudonymized into the normalized contract in a temp dir.
demo <- "workbench/public/demo"
if (file.exists(file.path(demo, "counts.tsv"))) {
  ct <- read.delim(file.path(demo, "counts.tsv"), check.names = FALSE, colClasses = "character")
  dn <- read.delim(file.path(demo, "donors.tsv"), check.names = FALSE, colClasses = "character")
  sg <- read.delim(file.path(demo, "signature.tsv"), colClasses = "character")
  dn <- dn[match(names(ct)[-1], dn$donor), ]
  gmap <- setNames(sprintf("G%06d", seq_len(nrow(ct))), ct$gene)
  dmap <- sprintf("D%03d", seq_len(ncol(ct) - 1))
  m <- matrix(as.numeric(as.matrix(ct[, -1])), nrow(ct),
              dimnames = list(unname(gmap), dmap))
  sg <- sg[sg$gene %in% ct$gene, ]
  cov <- as.matrix(sapply(dn[, -(1:2), drop = FALSE], as.numeric))
  xd <- list(m = m, grp = dn$group, cov = matrix(cov, ncol(m)),
             up = unname(gmap[sg$gene[sg$direction == "up"]]),
             down = unname(gmap[sg$gene[sg$direction == "down"]]))
  rd <- run_cli(write_in(xd)); rd2 <- run_cli(write_in(xd), rob = FALSE)
  check("demo runs", rd$status == 0)
  check("demo primary invariant", identical(readLines(rd$out), readLines(rd2$out)))
  td <- read_rb(rd$rb); sd <- o_score(xd$m, xd$up, xd$down); Xd <- o_design(xd)
  pr <- read.delim(rd$out)
  check("demo primary oracle", near(c(pr$estimate, pr$ci_low, pr$ci_high), o_fit(sd, Xd)))
  if (ncol(xd$cov) > 0)
    check("demo unadjusted oracle", near(nums(td[1, ], c("a", "b", "c")),
                                         o_fit(sd, Xd[, 1:2])))
  ld <- td[td$kind == "loo", ]
  check("demo loo oracle", ld$status == "complete" && near(nums(ld, c("d", "e")), range(o_loo(xd))))
  check("demo planning oracle", near(nums(td[td$kind == "planning", ], c("b", "c", "d")),
                                     o_planning(Xd)$p))
  cat("DEMO primary:", readLines(rd$out)[2], "\nDEMO sidecar:\n")
  writeLines(readLines(rd$rb))
} else check("demo files present", FALSE)

unlink(root, recursive = TRUE)
cat(if (n_fail) sprintf("%d FAILED\n", n_fail) else "ALL PASS\n")
quit(status = as.integer(n_fail > 0))

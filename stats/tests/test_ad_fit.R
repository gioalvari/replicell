# Run from repo root: Rscript --vanilla stats/tests/test_ad_fit.R
# Synthetic data only; no real or individual data.
source("stats/R/score.R")
source("stats/ad_fit.R")

n_fail <- 0L
check <- function(name, ok) {
  if (isTRUE(ok)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}
throws <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
near <- function(a, b, tol = 1e-9) isTRUE(all.equal(unname(a), unname(b),
                                                      tolerance = tol))

set.seed(7)
n <- 80L; g <- 60L
ids <- sprintf("D%03d", seq_len(n))
genes <- sprintf("ENSG%011d", seq_len(g))
adnc <- c(rep("High", 39), rep("Intermediate", 20), rep("Low", 11),
          rep("Not AD", 10))[sample(n)]
donors <- data.frame(pseudonym = ids, adnc = adnc,
                     age = sample(c("65 to 77", "78 to 89", "90+"), n, TRUE),
                     sex = sample(c("Female", "Male"), n, TRUE),
                     pmi = sample(c("<6", "6-12", ">12"), n, TRUE),
                     n_cells = as.character(sample(50:900, n, TRUE)),
                     stringsAsFactors = FALSE)
counts <- matrix(rpois(g * n, 30), g, n, dimnames = list(genes, ids))
counts[1:10, adnc %in% AD_HIGHER] <- counts[1:10, adnc %in% AD_HIGHER] * 2
counts[60, ] <- 0
sig <- data.frame(stable_ensg = genes[1:34],
                  direction = c(rep("up", 21), rep("down", 13)),
                  exact = c(rep(TRUE, 33), FALSE), stringsAsFactors = FALSE)
sig$direction[34] <- "down"; sig$direction[21] <- "up"
inp <- list(counts = counts, donors = donors, sig = sig)

# Independent reference: DGEList TMM + manual HC3.
ref_fit <- function(cn, dn, sg, rhs) {
  keep <- rowSums(cn) > 0
  y <- edgeR::DGEList(cn[keep, ])
  y <- edgeR::calcNormFactors(y, method = "TMM")
  lc <- edgeR::cpm(cn, lib.size = y$samples$lib.size * y$samples$norm.factors,
                   log = TRUE, prior.count = 2)
  s <- colMeans(lc[sg$stable_ensg[sg$direction == "up"], , drop = FALSE]) -
    colMeans(lc[sg$stable_ensg[sg$direction == "down"], , drop = FALSE])
  grp <- as.numeric(dn$adnc %in% c("High", "Intermediate"))
  X <- cbind(1, grp)
  for (v in rhs) {
    f <- factor(dn[[v]]); lv <- levels(f)[-1]
    X <- cbind(X, sapply(lv, function(l) as.numeric(f == l)))
  }
  XtXi <- solve(crossprod(X))
  b <- XtXi %*% crossprod(X, s); e <- as.numeric(s - X %*% b)
  h <- rowSums((X %*% XtXi) * X)
  V <- XtXi %*% crossprod(X * (e / (1 - h))) %*% XtXi
  c(est = b[2], se = sqrt(V[2, 2]), df = nrow(X) - ncol(X))
}

res <- ad_analyses(inp)
check("columns", identical(names(res), AD_OUT_COLS))
check("rows", identical(res$analysis,
                        c("primary", "exact33", "no_pmi", "unadjusted",
                          "high_only")))
r <- ref_fit(counts, donors, sig, c("age", "sex", "pmi"))
check("primary est", near(res$estimate[1], r["est"]))
check("primary HC3 se", near(res$se[1], r["se"]))
check("primary df 73", res$df[1] == 73 && r["df"] == 73)
check("p and CI", near(res$p_value[1], 2 * pt(-abs(r["est"] / r["se"]), 73)) &&
        near(res$ci_low[1], r["est"] - qt(.975, 73) * r["se"]))
check("counts", res$n_case[1] == 59 && res$n_control[1] == 21 &&
        res$n_case[5] == 39 && res$n_control[5] == 21)
check("positive direction", res$estimate[1] > 0)
r2 <- ref_fit(counts, donors, sig[sig$exact, ], c("age", "sex", "pmi"))
check("exact33", near(res$estimate[2], r2["est"]) && near(res$se[2], r2["se"]))
r3 <- ref_fit(counts, donors, sig, c("age", "sex"))
check("no_pmi", near(res$se[3], r3["se"]) && res$df[3] == 75)
r4 <- ref_fit(counts, donors, sig, character(0))
check("unadjusted", near(res$se[4], r4["se"]) && res$df[4] == 78)
k <- donors$adnc != "Intermediate"
r5 <- ref_fit(counts[, k], donors[k, ], sig, c("age", "sex", "pmi"))
check("high_only", near(res$estimate[5], r5["est"]) && near(res$se[5], r5["se"]))
loo3 <- ref_fit(counts[, -3], donors[-3, ], sig, c("age", "sex", "pmi"))["est"]
check("LOO fields", res$loo_n[1] == 80 && res$loo_min[1] <= loo3 &&
        res$loo_max[1] >= loo3 && all(is.na(res$loo_n[-1])) &&
        all(is.na(res$loo_min[-1])))

# Validation failures.
bad <- inp; bad$donors$adnc[1] <- "Reference"
check("bad adnc", throws(ad_analyses(bad)))
bad <- inp; bad$donors$sex <- "Female"
check("rank deficient", throws(ad_analyses(bad)))
bad <- inp; bad$donors$pmi[1] <- "unique"
check("leverage one", throws(ad_analyses(bad)))

# File round trip + overwrite refusal + permissions.
td <- tempfile("adfit"); dir.create(td)
write.table(cbind(stable_ensg = genes, as.data.frame(counts)),
            file.path(td, "counts.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
write.table(donors, file.path(td, "donors.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
write.table(sig, file.path(td, "signature.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
rd <- ad_read_inputs(td)
check("read roundtrip", identical(rd$counts, counts) &&
        identical(rd$sig$exact, sig$exact))
out <- file.path(td, "out.tsv")
ad_write(res, out)
check("mode 0600", format(file.info(out)$mode) == "600")
check("refuse overwrite", throws(ad_write(res, out)))
back <- read.delim(out)
check("header", identical(names(back), AD_OUT_COLS) && is.na(back$loo_n[2]))
check("written est", near(back$estimate[1], res$estimate[1], 1e-14))
dn2 <- donors; dn2 <- dn2[c(2, 1, 3:80), ]
write.table(dn2, file.path(td, "donors.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
check("order mismatch", throws(ad_read_inputs(td)))
write.table(donors[-1, ], file.path(td, "donors.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
check("missing donor", throws(ad_read_inputs(td)))
unlink(td, recursive = TRUE)

cat(if (n_fail) sprintf("%d FAILED\n", n_fail) else "ALL PASSED\n")
quit(status = as.integer(n_fail > 0))

# Run from repo root: Rscript --vanilla stats/tests/test_score.R
source("stats/R/score.R")

n_fail <- 0L
check <- function(name, ok) {
  if (isTRUE(ok)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}
throws <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
near <- function(a, b, tol = 1e-10) isTRUE(all.equal(unname(a), unname(b),
                                                       tolerance = tol))

set.seed(1)
mk <- function(g = 40, d = 6) {
  m <- matrix(rpois(g * d, 50), g, d,
              dimnames = list(sprintf("ENSG%011d", seq_len(g)),
                              paste0("D", seq_len(d))))
  m[, 2] <- m[, 2] * 3L          # different library sizes
  m[5, ] <- 0                    # zero-total mapped gene
  m[7, c(1, 3)] <- 0             # sporadic zeros
  storage.mode(m) <- "double"
  m
}

# 1. Analytical balanced case: identical columns -> TMM factors 1.
col <- c(10, 30, 60, 100)
b <- matrix(rep(col, 3), 4, 3,
            dimnames = list(c("G1", "G2", "G3", "G4"), c("A", "B", "C")))
L <- sum(col)
exp_lc <- log2((col + 2) / (L + 4) * 1e6)
lc <- signature_logcpm(b)
check("balanced logcpm", near(lc[, "A"], exp_lc) && near(lc[, "C"], exp_lc))
s <- signature_score(b, up = c("G3", "G4"), down = c("G1"))
check("balanced score",
      near(s, rep(mean(exp_lc[3:4]) - exp_lc[1], 3)) &&
        identical(names(s), c("A", "B", "C")))

# 2. DGEList reference with differing libraries and zeros.
m <- mk()
keep <- rowSums(m) > 0
ref_nf <- edgeR::normLibSizes(edgeR::DGEList(m[keep, ]))$samples$norm.factors
y <- edgeR::DGEList(m)
y$samples$norm.factors <- ref_nf
ref <- edgeR::cpm(y, log = TRUE, prior.count = 2)
lc <- signature_logcpm(m)
check("DGEList reference", near(lc, ref))
check("all rows in order", identical(dimnames(lc), dimnames(m)))
check("zero-total row finite", all(is.finite(lc[5, ])))
up <- rownames(m)[c(1, 5, 9)]; down <- rownames(m)[c(2, 3)]
s <- signature_score(m, up, down)
check("score matches reference",
      near(s, colMeans(ref[up, ]) - colMeans(ref[down, ])))

# 3. Orientation: swapping arms negates.
check("orientation", near(signature_score(m, down, up), -s))
hi <- b; hi["G1", "A"] <- 500
s2 <- signature_score(hi, up = "G1", down = "G4")
check("up gene increase raises score", s2["A"] > s2["B"])

# 4. Invariance.
check("arm order", near(signature_score(m, rev(up), rev(down)), s))
p <- sample(nrow(m))
check("row permutation", near(signature_score(m[p, ], up, down), s))
q <- rev(seq_len(ncol(m)))
sq <- signature_score(m[, q], up, down)
check("column permutation", near(sq, s[q]) && identical(names(sq), names(s)[q]))
mi <- m; storage.mode(mi) <- "integer"
check("integer storage", near(signature_score(mi, up, down), s))

# 5. Invalid data.
bad <- function(f) { x <- m; f(x) }
check("non-matrix", throws(signature_logcpm(as.data.frame(m))))
check("negative", throws(bad(function(x) { x[1, 1] <- -1; signature_logcpm(x) })))
check("non-integer", throws(bad(function(x) { x[1, 1] <- 1.5; signature_logcpm(x) })))
check("NA", throws(bad(function(x) { x[1, 1] <- NA; signature_logcpm(x) })))
check("Inf", throws(bad(function(x) { x[1, 1] <- Inf; signature_logcpm(x) })))
check("empty library", throws(bad(function(x) { x[, 1] <- 0; signature_logcpm(x) })))
check("dup rownames", throws(bad(function(x) {
  rownames(x)[2] <- rownames(x)[1]; signature_logcpm(x) })))
check("NA colname", throws(bad(function(x) {
  colnames(x)[1] <- NA; signature_logcpm(x) })))
check("no dimnames", throws(signature_logcpm(unname(m))))
check("one donor", throws(signature_logcpm(m[, 1, drop = FALSE])))
check("logical", throws(signature_logcpm(m > 0)))

# 6. Missing mappings / invalid arms.
check("missing up ID", throws(signature_score(m, c(up, "ENSGNOPE"), down)))
check("missing down ID", throws(signature_score(m, up, "ENSGNOPE")))
check("empty arm", throws(signature_score(m, character(0), down)))
check("NA arm", throws(signature_score(m, c(up, NA), down)))
check("dup arm", throws(signature_score(m, c(up, up[1]), down)))
check("overlap", throws(signature_score(m, up, c(down, up[1]))))
check("non-character arm", throws(signature_score(m, 1:2, down)))
check("factor arm", throws(signature_score(m, factor(up), down)))

if (n_fail > 0L) stop(n_fail, " test(s) failed")
cat("All tests passed\n")

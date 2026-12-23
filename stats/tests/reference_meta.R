# Test-only independent reference for the Replicell v0.5 meta-analysis contract.
# Base R only. Usage:
#   Rscript --vanilla stats/tests/reference_meta.R <input.tsv> <reference.tsv>
# Input: tab-separated, header label, estimate, se.
# Output columns: omitted, estimate, se, ci_low, ci_high, tau2, q, i2_percent,
#   pred_low, pred_high ("all" = full fit; NA = not computed).
# k = 1: estimate/se only. k = 2: fixed effect estimate/se, q, i2 (descriptive).
# k >= 3: Paule-Mandel tau2, modified HKSJ CI (t, k-1). k >= 5: prediction
# interval (t, k-2). k >= 4: leave-one-study-out refits.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: reference_meta.R <input.tsv> <reference.tsv>")

d <- read.delim(args[[1]], colClasses = c("character", "numeric", "numeric"))
if (!identical(names(d), c("label", "estimate", "se"))) stop("bad header")
if (nrow(d) < 1L) stop("no studies")
if (anyDuplicated(d$label)) stop("duplicate labels")
if (any(!is.finite(d$estimate)) || any(!is.finite(d$se)) || any(d$se <= 0)) {
  stop("estimate must be finite and se finite > 0")
}

fit <- function(y, s) {
  k <- length(y)
  v <- s^2
  out <- c(estimate = NA, se = NA, ci_low = NA, ci_high = NA, tau2 = NA,
           q = NA, i2_percent = NA, pred_low = NA, pred_high = NA)
  if (k == 1L) {
    out[c("estimate", "se")] <- c(y, s)
    return(out)
  }
  w0 <- 1 / v
  mu0 <- sum(w0 * y) / sum(w0)
  q0 <- sum(w0 * (y - mu0)^2)
  out["q"] <- q0
  out["i2_percent"] <- if (q0 > 0) max(0, (q0 - (k - 1)) / q0) * 100 else 0
  if (k == 2L) {
    out[c("estimate", "se")] <- c(mu0, sqrt(1 / sum(w0)))
    return(out)
  }
  qgen <- function(t2) {
    w <- 1 / (v + t2)
    m <- sum(w * y) / sum(w)
    sum(w * (y - m)^2) - (k - 1)
  }
  tau2 <- 0
  if (qgen(0) > 0) {
    hi <- max(var(y), 1e-8)
    while (qgen(hi) > 0) hi <- hi * 2
    tau2 <- uniroot(qgen, c(0, hi), tol = 1e-12)$root
  }
  w <- 1 / (v + tau2)
  mu <- sum(w * y) / sum(w)
  qstar <- max(1, sum(w * (y - mu)^2) / (k - 1))
  se <- sqrt(qstar / sum(w))
  tc <- qt(0.975, k - 1)
  out[c("estimate", "se", "ci_low", "ci_high", "tau2")] <-
    c(mu, se, mu - tc * se, mu + tc * se, tau2)
  if (k >= 5L) {
    h <- qt(0.975, k - 2) * sqrt(tau2 + se^2)
    out[c("pred_low", "pred_high")] <- c(mu - h, mu + h)
  }
  out
}

rows <- list(c(omitted = "all", fit(d$estimate, d$se)))
if (nrow(d) >= 4L) {
  for (i in seq_len(nrow(d))) {
    rows[[length(rows) + 1L]] <-
      c(omitted = d$label[i], fit(d$estimate[-i], d$se[-i]))
  }
}
res <- as.data.frame(do.call(rbind, lapply(rows, function(r) {
  x <- as.list(r)
  x[-1] <- lapply(x[-1], function(z) {
    z <- as.numeric(z)
    if (is.na(z)) NA_character_ else formatC(z, digits = 15, format = "g")
  })
  x
})), stringsAsFactors = FALSE)
res[] <- lapply(res, unlist)
write.table(res, args[[2]], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

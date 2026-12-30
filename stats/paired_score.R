# Replicell v0.6 paired engine: within-donor signature-score differences.
#
# Usage: Rscript --vanilla stats/paired_score.R INPUT_DIR PAIRS_TSV OUTPUT_TSV DIAGNOSTICS_TSV
#
# INPUT_DIR is written by workbench.inputs.Prepared.write (counts.tsv, donors.tsv
# with no covariates, signature.tsv; pseudonymous D### columns). PAIRS_TSV has
# header "donor<TAB>pair", one row per counts column in the same order, pair a
# private pseudonym P###; every pair has exactly one case and one control.
#
# Equal reads: within each pair, reads of the deeper sample are removed at random
# (binomial thinning, fixed seed) down to the depth of the other one. Low counts
# shift log expression, and in pairs that shift alone could give a verdict
# (validation/random-sets/README.md).
# Score: stats/R/score.R on all 2n samples jointly (one TMM fit). d_i = score
# (case) - score(control) for pair i. Inference: one-sample t on d (estimate =
# mean, se = sd/sqrt(n), df = n - 1, 95% CI, two-sided p; ?stats::qt, ?stats::pt).
# Exact two-sided sign test with ties dropped (?stats::binom.test). Leave-one-
# pair-out drops both samples of a pair and recomputes TMM and scores; reports
# min, max and sign flips of the mean only. No pair-level output.

pr_fail <- function(msg) stop(msg, call. = FALSE)

PR_MIN_PAIRS <- 6L
PR_MAX_PAIRS <- 100L
PR_SD_TOL <- 1e-12
PR_THIN_SEED <- 20261228L

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else "stats"
  wb <- file.path(here, "workbench.R")
  if (!file.exists(wb)) pr_fail("workbench engine missing")
  # Sourced (not run): workbench.R only executes its main at top level.
  sys.source(wb, envir = globalenv())
})

pr_pairs <- function(path, d) {
  pt <- wb_read(path, "pairs")
  if (!identical(names(pt), c("donor", "pair"))) pr_fail("pairs header invalid")
  if (!identical(pt$donor, colnames(d$counts))) pr_fail("pairs do not match counts")
  if (ncol(d$cov) != 0L) pr_fail("paired analysis takes no covariates")
  if (any(!grepl("^P[0-9]{3,}$", pt$pair))) pr_fail("pair labels invalid")
  ids <- sort(unique(pt$pair)) # fixed order: thinning must not depend on columns
  n <- length(ids)
  if (n < PR_MIN_PAIRS || n > PR_MAX_PAIRS) pr_fail("number of pairs out of range")
  case_col <- integer(n)
  ctrl_col <- integer(n)
  for (i in seq_len(n)) {
    cols <- which(pt$pair == ids[i])
    if (length(cols) != 2L || sum(d$case[cols]) != 1) pr_fail("incomplete pair")
    case_col[i] <- cols[d$case[cols] == 1]
    ctrl_col[i] <- cols[d$case[cols] == 0]
  }
  list(case = case_col, control = ctrl_col)
}

# Same total in both samples of a pair. The draw does not depend on gene order
# or pair order/IDs: each pair derives its own deterministic seed from its counts.
pr_equalise <- function(counts, case_col, ctrl_col, seed = PR_THIN_SEED) {
  genes <- order(rownames(counts), method = "radix")
  w <- seq_along(genes)
  w1 <- w %% 997
  w2 <- (w + 31) %% 991
  total <- colSums(counts)
  for (i in seq_along(case_col)) {
    pair <- c(case_col[i], ctrl_col[i])
    j <- pair[which.max(total[pair])]
    p <- min(total[pair]) / total[j]
    if (p < 1) {
      if (!is.null(seed)) {
        x <- counts[genes, case_col[i]]
        y <- counts[genes, ctrl_col[i]]
        pair_seed <- as.integer(
          (as.numeric(seed) + sum((x %% 65521) * w1) + sum((y %% 65521) * w2)) %%
            2147483647
        )
        set.seed(pair_seed, kind = "Mersenne-Twister",
                 normal.kind = "Inversion", sample.kind = "Rejection")
      }
      counts[genes, j] <- stats::rbinom(length(genes), counts[genes, j], p)
    }
  }
  if (any(!is.finite(counts))) stop("thinning failed")
  counts
}

pr_diffs <- function(counts, up, down, case_col, ctrl_col) {
  keep <- c(case_col, ctrl_col)
  s <- tryCatch(signature_score(counts[, keep, drop = FALSE], up, down),
                error = function(e) pr_fail("scoring failed"))
  n <- length(case_col)
  dd <- unname(s[seq_len(n)] - s[n + seq_len(n)])
  if (any(!is.finite(dd))) pr_fail("non-finite differences")
  dd
}

pr_fit <- function(d, p) {
  dd <- pr_diffs(d$counts, d$up, d$down, p$case, p$control)
  n <- length(dd)
  est <- mean(dd)
  sdv <- stats::sd(dd)
  if (!is.finite(sdv) || sdv <= PR_SD_TOL * max(1, abs(est)))
    pr_fail("degenerate differences")
  se <- sdv / sqrt(n)
  df <- n - 1L
  q <- stats::qt(0.975, df)
  tval <- est / se
  pval <- 2 * stats::pt(abs(tval), df, lower.tail = FALSE)
  npos <- sum(dd > 0)
  nnz <- sum(dd != 0)
  sign_p <- if (nnz == 0L) 1 else stats::binom.test(npos, nnz, 0.5)$p.value
  loo <- vapply(seq_len(n), function(i) {
    mean(pr_diffs(d$counts, d$up, d$down, p$case[-i], p$control[-i]))
  }, numeric(1))
  if (any(!is.finite(loo))) pr_fail("non-finite leave-one-out")
  vals <- c(est, se, q, pval, sign_p, loo)
  if (any(!is.finite(vals))) pr_fail("non-finite result")
  data.frame(estimate = est, se = se, df = df,
             ci_low = est - q * se, ci_high = est + q * se,
             p_value = min(1, pval), sign_p_value = min(1, sign_p),
             loo_min = min(loo), loo_max = max(loo),
             loo_flips = sum(sign(loo) != sign(est)),
             r_version = as.character(getRversion()),
             edger_version = as.character(utils::packageVersion("edgeR")),
             stringsAsFactors = FALSE)
}

# Mean paired difference and its SE for every column of a samples x sets matrix.
pr_fit_many <- function(p) function(Y) {
  D <- Y[p$case, , drop = FALSE] - Y[p$control, , drop = FALSE]
  m <- colMeans(D)
  list(estimate = m,
       se = sqrt(colSums((D - rep(m, each = nrow(D)))^2) / (nrow(D) - 1) / nrow(D)))
}

pr_main <- function(args) {
  if (length(args) != 4L)
    pr_fail("usage: paired_score.R INPUT_DIR PAIRS_TSV OUTPUT_TSV DIAGNOSTICS_TSV")
  if (!requireNamespace("edgeR", quietly = TRUE)) pr_fail("edgeR unavailable")
  wb_check_out(args[3])
  wb_check_out(args[4])
  d <- wb_load(args[1])
  p <- pr_pairs(args[2], d)
  raw <- d$counts
  d$counts <- pr_equalise(raw, p$case, p$control)
  res <- pr_fit(d, p)
  wb_write_lines(wb_diagnostics_lines(d, args[1], pr_fit_many(p), res$df, res, NULL,
                                      raw),
                 args[4])
  wb_write(res, args[3])
  invisible(NULL)
}

if (!interactive() && sys.nframe() == 0L) {
  status <- tryCatch({ pr_main(commandArgs(TRUE)); 0L },
                     error = function(e) {
                       cat("paired error:", conditionMessage(e), "\n", file = stderr())
                       1L })
  quit(save = "no", status = status)
}

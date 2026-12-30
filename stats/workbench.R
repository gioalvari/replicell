# Workbench v0.2 engine (docs/workbench-contract.md, "Internal boundaries").
#
# Usage: Rscript --vanilla stats/workbench.R INPUT_DIR OUTPUT_TSV [ROBUSTNESS_TSV [DIAGNOSTICS_TSV]]
# Optional third argument: v0.3 diagnostics sidecar (stats/R/workbench_robustness.R,
# docs/robustness-contract.md); optional fourth: v0.7 diagnostics
# (stats/R/workbench_diagnostics.R). The primary output is unchanged.
#
# INPUT_DIR holds normalized counts.tsv (gene, then donor columns),
# donors.tsv (donor, group, cov1..covK; K in 0..5; rows in counts order) and
# signature.tsv (gene, direction in up/down; mapped genes only).
# Score: stats/R/score.R (edgeR normLibSizes TMM, log2 CPM prior.count = 2,
# mean(up) - mean(down)), minus the same difference in background genes of similar
# expression (wb_control). Model: stats::lm(score ~ case + covariates) with
# intercept; HC2 via sandwich::vcovHC(type = "HC2") (?sandwich::vcovHC);
# two-sided t on Satterthwaite df for HC2 (Bell and McCaffrey 2002; wb_df).
# Output: one tab-separated row, header estimate se df ci_low ci_high p_value
# r_version edger_version sandwich_version. No donor-level output. Error
# messages never contain input values.

wb_fail <- function(msg) stop(msg, call. = FALSE)

WB_MAX_DONORS <- 200L
WB_MAX_GENES <- 60000L
WB_MAX_ENTRIES <- 4000000
WB_MAX_COV <- 5L
WB_MIN_GROUP <- 4L
WB_MIN_DF <- 3L
WB_LEVERAGE_MAX <- 1 - 1e-6

wb_read <- function(path, what) {
  if (!file.exists(path) || dir.exists(path)) wb_fail(paste(what, "missing"))
  if (file.access(path, 4L) != 0L) wb_fail(paste(what, "not readable"))
  x <- tryCatch(
    utils::read.delim(path, colClasses = "character", check.names = FALSE,
                      na.strings = character(0), quote = "",
                      comment.char = "", strip.white = FALSE),
    error = function(e) wb_fail(paste(what, "unreadable")))
  x
}

wb_num <- function(x, what) {
  if (any(!grepl("^[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$", x)))
    wb_fail(paste(what, "must be numeric"))
  v <- as.numeric(x)
  if (any(!is.finite(v))) wb_fail(paste(what, "must be finite"))
  v
}

wb_load <- function(dir) {
  if (!dir.exists(dir)) wb_fail("input directory missing")
  ct <- wb_read(file.path(dir, "counts.tsv"), "counts")
  dn <- wb_read(file.path(dir, "donors.tsv"), "donors")
  sg <- wb_read(file.path(dir, "signature.tsv"), "signature")

  if (ncol(ct) < 3L || names(ct)[1] != "gene") wb_fail("counts header invalid")
  donors <- names(ct)[-1]
  if (anyDuplicated(donors) || any(!nzchar(donors)))
    wb_fail("counts donor columns invalid")
  if (length(donors) > WB_MAX_DONORS) wb_fail("too many donors")
  if (nrow(ct) < 1L || nrow(ct) > WB_MAX_GENES) wb_fail("gene count out of bounds")
  if (nrow(ct) * length(donors) > WB_MAX_ENTRIES) wb_fail("too many count entries")
  genes <- ct$gene
  if (anyDuplicated(genes) || any(!nzchar(genes))) wb_fail("gene IDs invalid")
  raw <- as.matrix(ct[, -1, drop = FALSE])
  if (any(!grepl("^[0-9]+$", raw))) wb_fail("counts must be nonnegative integers")
  m <- matrix(as.numeric(raw), nrow(raw), ncol(raw),
              dimnames = list(genes, donors))
  if (any(!is.finite(m))) wb_fail("counts must be finite")
  if (any(colSums(m) <= 0)) wb_fail("every donor library must be positive")

  k <- ncol(dn) - 2L
  if (k < 0L || k > WB_MAX_COV ||
      !identical(names(dn), c("donor", "group", if (k > 0) paste0("cov", seq_len(k)))))
    wb_fail("donors header invalid")
  if (!identical(dn$donor, donors)) wb_fail("donors do not match counts order")
  if (any(!dn$group %in% c("case", "control"))) wb_fail("group must be case or control")
  case <- as.numeric(dn$group == "case")
  if (sum(case) < WB_MIN_GROUP || sum(1 - case) < WB_MIN_GROUP)
    wb_fail("each group needs at least 4 donors")
  cov <- matrix(numeric(0), length(donors), k)
  for (j in seq_len(k)) cov[, j] <- wb_num(dn[[j + 2L]], "covariates")
  colnames(cov) <- if (k > 0) paste0("cov", seq_len(k)) else character(0)

  if (!identical(names(sg), c("gene", "direction"))) wb_fail("signature header invalid")
  if (anyDuplicated(sg$gene)) wb_fail("signature genes duplicated")
  if (any(!sg$direction %in% c("up", "down"))) wb_fail("direction must be up or down")
  if (any(!sg$gene %in% genes)) wb_fail("signature genes not in counts")
  up <- sg$gene[sg$direction == "up"]
  down <- sg$gene[sg$direction == "down"]
  if (!length(up) || !length(down)) wb_fail("both signature arms must map")
  if (length(up) + length(down) >= length(genes))
    wb_fail("counts need background genes beyond the signature")
  list(counts = m, case = case, cov = cov, up = up, down = down)
}

# Expression bins over all genes, shared with the random gene sets.
WB_BINS <- 20L
WB_BIN_GENES <- 50L
wb_n_bins <- function(level) max(1L, min(WB_BINS, length(level) %/% WB_BIN_GENES))
wb_bins <- function(level, bins)
  ceiling(rank(level, ties.method = "first") * bins / length(level))

# Score that background genes of similar expression would give each donor. Uneven
# cells or reads move it as they move the signature (validation/verdict/README.md).
# Fewer bins are used if one holding signature genes lacks background genes.
WB_MIN_CONTROL <- 10L
wb_control <- function(lc, up, down) {
  iu <- match(up, rownames(lc)); id <- match(down, rownames(lc))
  level <- rowMeans(lc)
  bins <- wb_n_bins(level)
  repeat {
    bin <- wb_bins(level, bins)
    pool <- tabulate(bin[-c(iu, id)], bins)
    if (bins == 1L || all(pool[unique(bin[c(iu, id)])] >= WB_MIN_CONTROL)) break
    bins <- bins %/% 2L
  }
  w <- tabulate(bin[iu], bins) / length(iu) - tabulate(bin[id], bins) / length(id)
  g <- w[bin] / pool[bin]
  g[c(iu, id)] <- 0
  drop(crossprod(lc, g))
}

wb_score <- function(counts, up, down) {
  .check_counts(counts)
  .check_arm(up, "up", counts)
  .check_arm(down, "down", counts)
  if (length(intersect(up, down)) > 0L) .stop_score("up and down overlap")
  lc <- signature_logcpm(counts)
  s <- colMeans(lc[up, , drop = FALSE]) - colMeans(lc[down, , drop = FALSE]) -
    wb_control(lc, up, down)
  s <- stats::setNames(as.numeric(s), colnames(counts))
  if (any(!is.finite(s))) .stop_score("non-finite score")
  s
}

# Satterthwaite df of the HC2 variance of the case coefficient under equal
# variances: tr(MD)^2 / tr(MDMD), M = I - H, D = diag(a^2 / (1 - h)). It equals
# the residual df in balanced two-group designs and is smaller otherwise.
wb_df <- function(X) {
  qrx <- qr(X)
  if (qrx$rank < ncol(X)) wb_fail("rank-deficient design")
  Q <- qr.Q(qrx)
  h <- rowSums(Q^2)
  a <- drop(t(backsolve(qr.R(qrx), t(Q)))[, match("case", colnames(X)[qrx$pivot])])
  M <- diag(nrow(X)) - tcrossprod(Q)
  d <- a^2 / (1 - h)
  sum(a^2)^2 / sum(M^2 * outer(d, d))
}

# Shared OLS + HC2 fit with the v0.2 guards. X has intercept and "case".
wb_core <- function(score, X) {
  if (!is.finite(stats::var(score)) || stats::var(score) <= 0)
    wb_fail("degenerate scores")
  qrx <- qr(X)
  if (qrx$rank < ncol(X)) wb_fail("rank-deficient design")
  df <- nrow(X) - ncol(X)
  if (df < WB_MIN_DF) wb_fail("fewer than 3 residual df")
  dat <- data.frame(y = unname(score), X[, -1, drop = FALSE])
  lmf <- stats::lm(y ~ ., data = dat)
  h <- stats::hatvalues(lmf)
  if (any(h >= WB_LEVERAGE_MAX)) wb_fail("leverage approaching one")
  r <- stats::residuals(lmf)
  if (sum(r^2) <= 1e-12 * sum((score - mean(score))^2) || all(abs(r) < 1e-12))
    wb_fail("degenerate residuals")
  V <- sandwich::vcovHC(lmf, type = "HC2")
  est <- unname(stats::coef(lmf)["case"])
  se <- sqrt(unname(V["case", "case"]))
  if (!is.finite(est) || !is.finite(se) || se <= 0) wb_fail("invalid HC2 fit")
  df <- wb_df(X)
  if (!is.finite(df) || df <= 0) wb_fail("invalid degrees of freedom")
  q <- stats::qt(0.975, df)
  list(estimate = est, se = se, df = df,
       ci_low = est - q * se, ci_high = est + q * se)
}

wb_fit <- function(d) {
  score <- tryCatch(wb_score(d$counts, d$up, d$down),
                    error = function(e) wb_fail("scoring failed"))
  if (!is.finite(stats::var(score)) || stats::var(score) <= 0)
    wb_fail("degenerate scores")
  X <- cbind("(Intercept)" = 1, case = d$case, d$cov)
  f <- wb_core(score, X)
  est <- f$estimate; se <- f$se; df <- f$df; q <- stats::qt(0.975, df)
  tval <- est / se
  data.frame(estimate = est, se = se, df = df,
             ci_low = est - q * se, ci_high = est + q * se,
             p_value = 2 * stats::pt(abs(tval), df, lower.tail = FALSE),
             r_version = as.character(getRversion()),
             edger_version = as.character(utils::packageVersion("edgeR")),
             sandwich_version = as.character(utils::packageVersion("sandwich")),
             stringsAsFactors = FALSE)
}

wb_check_out <- function(out) {
  od <- dirname(out)
  if (!dir.exists(od)) wb_fail("output directory missing")
  if (dir.exists(out)) wb_fail("output path is a directory")
  if (file.access(od, 2L) != 0L) wb_fail("output directory not writable")
  invisible(od)
}

wb_write_lines <- function(lines, out) {
  od <- wb_check_out(out)
  tmp <- tempfile(".wb", tmpdir = od)
  ok <- tryCatch({
    writeLines(lines, tmp, useBytes = TRUE)
    file.rename(tmp, out)
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!isTRUE(ok)) { unlink(tmp); wb_fail("cannot write output") }
  invisible(out)
}

wb_write <- function(res, out) {
  fmt <- function(v) if (is.numeric(v)) sprintf("%.17g", v) else v
  line <- paste(vapply(res, fmt, ""), collapse = "\t")
  wb_write_lines(c(paste(names(res), collapse = "\t"), line), out)
}

wb_main <- function(args) {
  if (!length(args) %in% 2:4)
    wb_fail("usage: workbench.R INPUT_DIR OUTPUT_TSV [ROBUSTNESS_TSV [DIAGNOSTICS_TSV]]")
  for (p in c("edgeR", "sandwich"))
    if (!requireNamespace(p, quietly = TRUE)) wb_fail("required package unavailable")
  wb_check_out(args[2])
  side <- args[-(1:2)]
  for (p in side) {
    wb_check_out(p)
    if (normalizePath(dirname(p)) != normalizePath(dirname(args[2])))
      wb_fail("sidecar outputs must be beside the output")
  }
  if (anyDuplicated(basename(args[-1]))) wb_fail("outputs must be distinct files")
  d <- wb_load(args[1])
  res <- wb_fit(d)
  if (length(side)) {
    X <- cbind("(Intercept)" = 1, case = d$case, d$cov)
    lines <- list(wb_robustness_lines(wb_robustness(d, res)))
    if (length(side) == 2L)
      lines[[2]] <- wb_diagnostics_lines(d, args[1], function(Y) wb_fit_many(Y, X),
                                         res$df, res, X)
    for (i in seq_along(side)) wb_write_lines(lines[[i]], side[i])
    ok <- tryCatch({ wb_write(res, args[2]); TRUE }, error = function(e) FALSE)
    if (!ok) { unlink(side); wb_fail("cannot write output") }
  } else {
    wb_write(res, args[2])
  }
  invisible(NULL)
}

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- if (length(f)) dirname(normalizePath(f[1])) else "stats"
  p <- file.path(here, "R", "score.R")
  if (!file.exists(p)) p <- file.path("stats", "R", "score.R")
  source(p)
  source(sub("score\\.R$", "workbench_robustness.R", p))
  source(sub("score\\.R$", "workbench_diagnostics.R", p))
})

if (!interactive() && sys.nframe() == 0L &&
    !nzchar(Sys.getenv("WORKBENCH_NO_MAIN"))) {
  status <- tryCatch({ wb_main(commandArgs(TRUE)); 0L },
                     error = function(e) {
                       cat("workbench error:", conditionMessage(e), "\n", file = stderr())
                       1L })
  quit(save = "no", status = status)
}

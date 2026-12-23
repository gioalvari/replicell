# Adams et al. 2020 (Sci Adv, doi:10.1126/sciadv.aba1983) Fig. 2B reference:
# AT2 share of epithelial cells per donor, IPF vs control, recomputed from the
# published per-donor cell counts (Table S7) and checked against Table S12.
# Usage: Rscript --vanilla stats/adams_reference.R S7.txt S12.txt out.tsv
# Output: aggregate key/value TSV only (no donor IDs), mode 0600, no overwrite.

.AR_SHA <- c(
  S7 = "9390ac4bb64f316a4256e08bf2aa9a7971a62ea84a0c0215283114296f566f14",
  S12 = "e9fcd9921b1f95b21aa7808682b5e9ddfa2d382a8f5d804b47d8d597bd2fc921"
)
.AR_SOURCE <- "Adams et al. 2020 Sci Adv Fig. 2B, https://doi.org/10.1126/sciadv.aba1983"
.AR_N <- c(donors = 78L, ipf = 32L, ctrl = 28L, copd = 18L)
.AR_TYPES <- 10L
.AR_FC_TOL <- 5e-9       # S12 FoldChange printed to 9 decimals
.AR_P_REL_TOL <- 0.0026  # S12 p printed to 3 significant digits

.ar_stop <- function(msg) stop(paste0("adams_reference: ", msg), call. = FALSE)

ar_sha256 <- function(path) {
  if (!file.exists(path)) .ar_stop("input missing")
  tool <- if (file.exists("/usr/bin/shasum")) c("/usr/bin/shasum", "-a", "256")
          else if (nzchar(Sys.which("sha256sum"))) Sys.which("sha256sum")
          else .ar_stop("no shasum/sha256sum available")
  out <- system2(tool[1], c(tool[-1], shQuote(path)), stdout = TRUE)
  if (!is.null(attr(out, "status"))) .ar_stop("hash tool failed")
  h <- sub("\\s.*$", "", out[1])
  if (!grepl("^[0-9a-f]{64}$", h)) .ar_stop("unreadable hash output")
  h
}

#' Read S12 and return the epithelial denominator types and the AT2 row.
ar_read_s12 <- function(path) {
  s12 <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  need <- c("CellType", "nIPF", "nCtrl", "FoldChange", "Wilcoxon_pValue", "Cell_Group")
  if (!all(need %in% names(s12))) .ar_stop("S12 missing columns")
  epi <- s12$CellType[s12$Cell_Group == "Epithelial"]
  epi <- sub("^Neuroendocrine$", "PNEC", epi)
  types <- unique(c(epi, "Aberrant Basaloid"))
  if (length(types) != .AR_TYPES || !"AT2" %in% types || !"Mesothelial" %in% types)
    .ar_stop("unexpected epithelial type set")
  at2 <- s12[s12$CellType == "AT2", , drop = FALSE]
  if (nrow(at2) != 1L) .ar_stop("S12 AT2 row")
  vals <- suppressWarnings(as.numeric(unlist(at2[1, need[2:5]])))
  if (anyNA(vals)) .ar_stop("S12 AT2 values not numeric")
  list(types = types, n_ipf = vals[1], n_ctrl = vals[2], fc = vals[3], p = vals[4])
}

#' Read S7: first column cellType, remaining columns integer counts by donor.
ar_read_s7 <- function(path) {
  s7 <- utils::read.delim(path, row.names = 1, check.names = FALSE,
                          stringsAsFactors = FALSE)
  if (ncol(s7) < 2L || names(s7)[1] != "cellType") .ar_stop("S7 layout")
  types <- s7[[1]]
  if (anyNA(types) || anyDuplicated(types)) .ar_stop("S7 cell types")
  m <- as.matrix(s7[, -1, drop = FALSE])
  if (!is.numeric(m) || anyNA(m) || any(m < 0) || any(m != round(m)))
    .ar_stop("S7 counts not non-negative integers")
  rownames(m) <- types
  m
}

#' Compute the reference statistics; returns aggregate values only.
ar_compute <- function(counts, s12_ref, expect_n = .AR_N) {
  donors <- colnames(counts)
  grp <- ifelse(grepl("CO$", donors), "COPD",
         ifelse(grepl("I$", donors), "IPF", ifelse(grepl("C$", donors), "Ctrl", NA)))
  if (anyNA(grp)) .ar_stop("unrecognised donor suffix")
  got <- c(donors = length(donors), ipf = sum(grp == "IPF"),
           ctrl = sum(grp == "Ctrl"), copd = sum(grp == "COPD"))
  if (!identical(as.integer(got), as.integer(expect_n))) .ar_stop("donor group sizes")
  miss <- setdiff(s12_ref$types, rownames(counts))
  if (length(miss)) .ar_stop("epithelial types missing from S7")
  epi <- colSums(counts[s12_ref$types, , drop = FALSE])
  at2 <- counts["AT2", ]
  keep <- at2 > 0 & epi > 0 & grp != "COPD"
  frac <- at2[keep] / epi[keep]
  g <- grp[keep]
  x <- unname(frac[g == "IPF"]); y <- unname(frac[g == "Ctrl"])
  if (length(x) < 2L || length(y) < 2L) .ar_stop("too few donors with AT2 > 0")
  wt <- stats::wilcox.test(x, y, alternative = "two.sided", exact = TRUE)
  fc <- mean(x) / mean(y)
  checks <- c(
    n_ipf = length(x) == s12_ref$n_ipf,
    n_ctrl = length(y) == s12_ref$n_ctrl,
    fold_change = abs(fc - s12_ref$fc) <= .AR_FC_TOL,
    p_value = abs(wt$p.value - s12_ref$p) <= .AR_P_REL_TOL * s12_ref$p
  )
  list(n_ipf = length(x), n_ctrl = length(y),
       n_ipf_total = got[["ipf"]], n_ctrl_total = got[["ctrl"]],
       n_copd_excluded = got[["copd"]], n_types = length(s12_ref$types),
       types = s12_ref$types,
       mean_ipf = mean(x), mean_ctrl = mean(y), fold_change = fc,
       w_statistic = unname(wt$statistic), p_value = wt$p.value,
       ref = s12_ref, checks = checks)
}

ar_write <- function(res, out, hashes) {
  if (file.exists(out)) .ar_stop("output exists")
  f <- function(v) formatC(v, digits = 15, format = "g")
  rows <- c(
    source = .AR_SOURCE,
    endpoint = "AT2 cells / epithelial cells per donor (donors with AT2 > 0)",
    contrast = "IPF vs control; COPD excluded",
    denominator_types = paste(res$types, collapse = ";"),
    n_types = res$n_types,
    n_ipf_total = res$n_ipf_total, n_ctrl_total = res$n_ctrl_total,
    n_copd_excluded = res$n_copd_excluded,
    n_ipf = res$n_ipf, n_ctrl = res$n_ctrl,
    mean_ipf = f(res$mean_ipf), mean_ctrl = f(res$mean_ctrl),
    fold_change = f(res$fold_change),
    test = "two-sided exact Wilcoxon rank-sum (stats::wilcox.test, exact=TRUE)",
    w_statistic = f(res$w_statistic), p_value = f(res$p_value),
    published_fold_change = f(res$ref$fc), published_p_value = f(res$ref$p),
    published_n_ipf = res$ref$n_ipf, published_n_ctrl = res$ref$n_ctrl,
    fdr_note = "published FDR not recomputed",
    check_n = all(res$checks[c("n_ipf", "n_ctrl")]),
    check_fold_change = res$checks[["fold_change"]],
    check_p_value = res$checks[["p_value"]],
    s7_sha256 = hashes[["S7"]], s12_sha256 = hashes[["S12"]],
    r_version = R.version.string
  )
  old <- Sys.umask("077"); on.exit(Sys.umask(old), add = TRUE)
  tmp <- tempfile("adams_ref_", tmpdir = dirname(out))
  on.exit(unlink(tmp), add = TRUE)
  utils::write.table(data.frame(key = names(rows), value = unname(rows)), tmp,
                     sep = "\t", quote = FALSE, row.names = FALSE)
  Sys.chmod(tmp, "0600")
  if (file.exists(out)) .ar_stop("output exists")
  if (!file.rename(tmp, out)) .ar_stop("could not write output")
  invisible(out)
}

ar_run <- function(s7, s12, out, expected = .AR_SHA, expect_n = .AR_N) {
  if (file.exists(out)) .ar_stop("output exists")
  hashes <- c(S7 = ar_sha256(s7), S12 = ar_sha256(s12))
  if (!identical(unname(hashes), unname(expected[c("S7", "S12")])))
    .ar_stop("input hash mismatch")
  ref <- ar_read_s12(s12)
  res <- ar_compute(ar_read_s7(s7), ref, expect_n)
  if (!all(res$checks)) .ar_stop(paste("published check failed:",
    paste(names(res$checks)[!res$checks], collapse = ",")))
  ar_write(res, out, hashes)
  res
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) != 3L) .ar_stop("usage: adams_reference.R S7.txt S12.txt out.tsv")
  r <- ar_run(a[1], a[2], a[3])
  cat(sprintf("n_ipf=%d n_ctrl=%d FC=%.9f p=%.3g W=%g checks=%s\n", r$n_ipf,
              r$n_ctrl, r$fold_change, r$p_value, r$w_statistic,
              paste(names(r$checks), r$checks, sep = ":", collapse = ",")))
}

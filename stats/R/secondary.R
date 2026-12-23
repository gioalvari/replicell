# Secondary gene-wise analysis (STUDY_PROTOCOL.md section 9).
#
# Requires stats/R/model.R (design) and stats/R/score.R (count checks) to be
# sourced first. Choices, per the edgeR 4.10.7 reference manual
# (https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf,
# help pages normLibSizes, filterByExpr, glmQLFit, glmQLFTest):
# - TMM via normLibSizes on all nonzero-total rows with lib.size = column sums
#   of the full matrix (identical to score.R); factors stored in a DGEList so
#   effective library size = lib.size * norm.factors throughout.
# - Eligibility: filterByExpr(DGEList, design = X) with default thresholds;
#   for a DGEList it uses the effective (TMM-normalised) library sizes.
# - Fit: DGEList subset to eligible genes with keep.lib.sizes = TRUE, then
#   glmQLFit(legacy = FALSE, robust = FALSE, dispersion = NULL): edgeR v4
#   estimates the NB dispersion automatically (common dispersion of the top
#   `top.proportion` genes by AveLogCPM) and the QL dispersions with adjusted
#   deviances, borrowing information across ALL eligible genes (background
#   included), as section 9 requires.
# - glmQLFTest(coef = "t2d"); table$logFC is the log2 fold change
#   (glmFit coefficients are natural log; glmLRT/glmQLFTest convert to log2).
# - BH over the 78 primary mapped genes only; untestable mapped genes
#   (not eligible, incl. all-zero) get p = 1 and remain in the denominator.

.sec_stop <- function(msg) stop(paste0("run_secondary: ", msg), call. = FALSE)
.SEC_N_MAPPED <- 78L
.SEC_COLS <- c("stable_ensg", "direction", "testable", "log2fc", "p_value", "fdr")

.sec_mapping <- function(mapping, counts) {
  if (!is.data.frame(mapping)) .sec_stop("mapping must be a data.frame")
  need <- c("stable_ensg", "direction", "include_primary")
  if (length(setdiff(need, names(mapping)))) .sec_stop("mapping lacks required columns")
  for (c in names(mapping)) {
    if (!is.character(mapping[[c]]) || anyNA(mapping[[c]])) {
      .sec_stop(sprintf("mapping column '%s' must be character without NA", c))
    }
  }
  if (!all(mapping$include_primary %in% c("0", "1"))) .sec_stop("invalid include_primary")
  m <- mapping[mapping$include_primary == "1", , drop = FALSE]
  if (nrow(m) != .SEC_N_MAPPED) .sec_stop("expected exactly 78 primary mapped genes")
  if (!all(grepl("^ENSG[0-9]{11}$", m$stable_ensg))) .sec_stop("invalid stable ENSG IDs")
  if (anyDuplicated(m$stable_ensg)) .sec_stop("duplicate stable ENSG IDs")
  if (!all(m$direction %in% c("up", "down"))) .sec_stop("invalid direction")
  if (!all(m$stable_ensg %in% rownames(counts))) .sec_stop("mapped genes missing from counts")
  m
}

#' Gene-wise edgeR QL tests for the 78 primary mapped genes.
#'
#' @param counts Integer-valued numeric matrix, genes (stable ENSG) x donors.
#' @param donors Core donor data.frame as for fit_signature (extra cols ok).
#' @param mapping Manifest data.frame, all character columns.
#' @return data.frame with columns stable_ensg, direction, testable,
#'   log2fc, p_value, fdr in mapping (primary) order.
run_secondary <- function(counts, donors, mapping) {
  lib <- .check_counts(counts)
  m <- .sec_mapping(mapping, counts)

  # Design via the primary model's validator, aligned to count columns.
  dummy <- stats::setNames(rep(0, ncol(counts)), colnames(counts))
  X <- .fs_design(dummy, donors)$X
  rownames(X) <- colnames(counts)

  keep_tmm <- rowSums(counts) > 0
  nf <- edgeR::normLibSizes(counts[keep_tmm, , drop = FALSE],
                            lib.size = lib, method = "TMM")
  if (length(nf) != ncol(counts) || any(!is.finite(nf)) || any(nf <= 0)) {
    .sec_stop("invalid TMM normalisation factors")
  }
  y <- edgeR::DGEList(counts = counts, lib.size = lib, norm.factors = as.numeric(nf))
  elig <- edgeR::filterByExpr(y, design = X)
  elig <- elig & keep_tmm
  if (sum(elig) < 2L) .sec_stop("too few eligible genes")

  ye <- y[elig, , keep.lib.sizes = TRUE]
  fit <- edgeR::glmQLFit(ye, design = X, legacy = FALSE, robust = FALSE)
  qt <- edgeR::glmQLFTest(fit, coef = "t2d")
  tab <- qt$table

  testable <- m$stable_ensg %in% rownames(tab)
  lfc <- rep(NA_real_, nrow(m))
  p <- rep(1, nrow(m))
  i <- match(m$stable_ensg[testable], rownames(tab))
  lfc[testable] <- tab$logFC[i]
  p[testable] <- tab$PValue[i]
  if (any(!is.finite(lfc[testable])) || any(!is.finite(p)) || any(p < 0 | p > 1)) {
    .sec_stop("non-finite test results")
  }
  out <- data.frame(stable_ensg = m$stable_ensg, direction = m$direction,
                    testable = testable, log2fc = lfc, p_value = p,
                    fdr = stats::p.adjust(p, method = "BH"),
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out[, .SEC_COLS]
}

# Signature score on donor pseudobulk counts (STUDY_PROTOCOL.md sections 4-7).
#
# Normalisation follows the official Bioconductor edgeR 4.x reference manual
# (https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf):
# - normLibSizes(object, lib.size = NULL, method = "TMM") on a matrix (the
#   edgeR >= 4.0 name for the deprecated calcNormFactors, same algorithm)
#   returns one normalisation factor per column; lib.size defaults to the
#   column sums of the supplied matrix.
# - cpm(y, lib.size = colSums(y), log = TRUE, prior.count = 2) on a matrix
#   uses the supplied lib.size as the (effective) library size. For a DGEList,
#   cpm uses lib.size * norm.factors, which is the reference used in the tests.
# Zero-total genes are excluded from the TMM fit only; they do not change the
# column sums, and they are restored for log-CPM and scoring.

.stop_score <- function(...) stop(paste0(...), call. = FALSE)

.check_counts <- function(counts) {
  if (!is.matrix(counts) || !is.numeric(counts)) {
    .stop_score("counts must be a numeric matrix (genes x donors)")
  }
  if (nrow(counts) < 1L || ncol(counts) < 2L) {
    .stop_score("counts must have at least 1 gene and 2 donors")
  }
  if (any(!is.finite(counts)) || any(counts < 0) ||
      any(counts != round(counts))) {
    .stop_score("counts must be finite nonnegative integers")
  }
  check_names <- function(x, what) {
    if (is.null(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
      .stop_score(what, " names must be unique, nonmissing and nonempty")
    }
  }
  check_names(rownames(counts), "Row (gene ID)")
  check_names(colnames(counts), "Column (donor)")
  lib <- colSums(counts)
  if (any(!is.finite(lib)) || any(lib <= 0)) {
    .stop_score("every donor library must have a positive finite total")
  }
  invisible(lib)
}

.check_arm <- function(x, what, counts) {
  if (!is.character(x) || length(x) < 1L || anyNA(x) || any(!nzchar(x))) {
    .stop_score(what, " must be a nonempty character vector without NA/empty")
  }
  if (anyDuplicated(x)) .stop_score(what, " contains duplicated IDs")
  missing <- setdiff(x, rownames(counts))
  if (length(missing) > 0L) {
    .stop_score(what, " IDs not in counts: ", paste(head(missing, 5L),
                                                    collapse = ", "))
  }
  invisible(x)
}

#' TMM-normalised log2 CPM (prior.count = 2), all rows in input order.
#'
#' @param counts Numeric matrix, genes x donors, unique dimnames.
#' @return Numeric matrix with the same dimnames as `counts`.
signature_logcpm <- function(counts) {
  lib <- .check_counts(counts)
  keep <- rowSums(counts) > 0
  if (sum(keep) < 1L) .stop_score("no gene with nonzero total")
  nf <- edgeR::normLibSizes(counts[keep, , drop = FALSE],
                               lib.size = lib, method = "TMM")
  if (length(nf) != ncol(counts) || any(!is.finite(nf)) || any(nf <= 0)) {
    .stop_score("invalid TMM normalisation factors")
  }
  eff <- lib * as.numeric(nf)
  out <- edgeR::cpm(counts, lib.size = eff, log = TRUE, prior.count = 2)
  out <- as.matrix(out)
  if (!identical(dim(out), dim(counts)) || any(!is.finite(out))) {
    .stop_score("non-finite or malformed log-CPM output")
  }
  dimnames(out) <- dimnames(counts)
  out
}

#' Signature score: mean log-CPM of up genes minus mean of down genes.
#'
#' @param counts Numeric matrix, genes x donors.
#' @param up,down Disjoint character vectors of row IDs.
#' @return Named numeric vector, one score per donor.
signature_score <- function(counts, up, down) {
  .check_counts(counts)
  .check_arm(up, "up", counts)
  .check_arm(down, "down", counts)
  if (length(intersect(up, down)) > 0L) .stop_score("up and down overlap")
  lc <- signature_logcpm(counts)
  s <- colMeans(lc[up, , drop = FALSE]) - colMeans(lc[down, , drop = FALSE])
  s <- stats::setNames(as.numeric(s), colnames(counts))
  if (any(!is.finite(s))) .stop_score("non-finite score")
  s
}

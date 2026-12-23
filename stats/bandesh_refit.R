# Local re-implementation of the Bandesh et al. beta-cell ND vs T2D pseudobulk
# edgeR analysis (edgeR_fun, include.chemistry = TRUE).
#
# Attribution: logic transcribed by hand from functions.R lines 226-271
# (function edgeR_fun) in Rmarkdown.zip, Zenodo record 14656366
# (https://doi.org/10.5281/zenodo.14656366), Bandesh et al., licensed
# CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Changes: input
# validation, explicit checks, output writing. The external code is never
# sourced or evaluated.
#
# edgeR calls (edgeR reference manual, help pages DGEList, calcNormFactors
# [alias of normLibSizes, TMM default], estimateDisp, glmFit, glmLRT, topTags
# [adjust.method = "BH" default]):
# https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf
#
# Usage:
#   Rscript --vanilla stats/bandesh_refit.R PATH_BetaPseudobulk.rds \
#     EXPECTED_EDGER_VERSION NEWDIR

.BR_SHA256 <- "ea16aa84ac8bdd8c38f650aa640db95702031b8b48f9b0cdfeba62529420f923"
.BR_COND <- c("ND", "T2D")
.BR_DESIGN_COLS <- c("Chemistry", "Condition", "Sex", "BMI", "Race", "HbA1c",
                     "Age", "Ncells")
.BR_LEVELS <- list(Chemistry = c("V2", "V3"), Sex = c("F", "M"),
                   Race = c("AA", "H", "W"))
.BR_DESIGN_NAMES <- c("ND", "T2D", "V3", "Male", "Hispanic", "White", "BMI", "Age")
.BR_LFC <- 0.585
.BR_FDR <- 0.05

.br_stop <- function(msg) stop(paste0("bandesh_refit: ", msg), call. = FALSE)

#' SHA256 of a file via the system tool, before any deserialisation.
br_sha256 <- function(path) {
  tool <- if (file.exists("/usr/bin/shasum")) c("/usr/bin/shasum", "-a", "256")
          else if (nzchar(Sys.which("sha256sum"))) Sys.which("sha256sum")
          else .br_stop("no shasum/sha256sum available")
  out <- system2(tool[1], c(tool[-1], shQuote(path)), stdout = TRUE)
  if (!is.null(attr(out, "status"))) .br_stop("hash tool failed")
  h <- sub("\\s.*$", "", out[1])
  if (!grepl("^[0-9a-f]{64}$", h)) .br_stop("unreadable hash output")
  h
}

#' Validate the pseudobulk list; return list(Counts, Design) (no IDs echoed).
br_validate <- function(data) {
  if (!is.list(data) || !all(c("Counts", "Design") %in% names(data))) {
    .br_stop("object must be a list with Counts and Design")
  }
  cn <- data$Counts
  ds <- data$Design
  if (!is.data.frame(cn) && !is.matrix(cn)) .br_stop("Counts must be data.frame/matrix")
  if (!is.data.frame(ds)) .br_stop("Design must be a data.frame")
  m <- as.matrix(cn)
  if (!is.numeric(m) || any(!is.finite(m)) || any(m < 0) || any(m != round(m))) {
    .br_stop("Counts must be finite nonnegative integers")
  }
  g <- rownames(cn)
  if (is.null(g) || anyNA(g) || any(!nzchar(g)) || anyDuplicated(g)) {
    .br_stop("gene rownames missing/duplicated")
  }
  sc <- colnames(cn)
  sr <- rownames(ds)
  for (k in list(sc, sr)) {
    if (is.null(k) || anyNA(k) || any(!nzchar(k)) || anyDuplicated(k)) {
      .br_stop("sample keys not readable/unique")
    }
  }
  # Orientation: genes in rows, donors in columns matching Design rows.
  if (nrow(ds) != ncol(cn) || nrow(cn) <= ncol(cn)) .br_stop("unexpected orientation")
  if (!identical(sc, sr)) {
    if (!setequal(sc, sr)) .br_stop("Counts columns and Design rows do not match")
    .br_stop("Counts columns and Design rows in different order")
  }
  miss <- setdiff(.BR_DESIGN_COLS, names(ds))
  if (length(miss)) .br_stop(paste("Design lacks:", paste(miss, collapse = ",")))
  for (v in c("Condition", names(.BR_LEVELS))) {
    x <- ds[[v]]
    if (!is.character(x) || anyNA(x)) .br_stop(sprintf("%s must be character", v))
  }
  if (!all(ds$Condition %in% c("ND", "PD", "T2D"))) .br_stop("unknown Condition")
  for (v in names(.BR_LEVELS)) {
    if (!all(ds[[v]] %in% .BR_LEVELS[[v]])) .br_stop(sprintf("unknown %s values", v))
  }
  for (v in c("BMI", "Age")) {
    x <- suppressWarnings(as.numeric(as.character(ds[[v]])))
    if (any(!is.finite(x))) .br_stop(sprintf("%s not finite numeric", v))
  }
  list(Counts = cn, Design = ds)
}

#' Faithful edgeR_fun(data, "ND", "T2D", include.chemistry = TRUE).
#' Returns list(table, design, n) with table = topTags data.frame.
br_edger_fun <- function(data, cond.1 = "ND", cond.2 = "T2D") {
  y <- data$Counts
  desi <- data$Design
  group <- factor(desi$Condition)
  y <- edgeR::DGEList(counts = y, group = group)

  ww <- which(desi$Condition == cond.1 | desi$Condition == cond.2)
  y1 <- y[, ww]
  desi1 <- desi[ww, ]
  if (any(desi1$Condition == "PD")) .br_stop("PD donors not excluded")
  n <- c(ND = sum(desi1$Condition == "ND"), T2D = sum(desi1$Condition == "T2D"))
  if (any(n < 2L)) .br_stop("fewer than 2 donors in a group")

  r1 <- rowSums(y1$counts[, y1$samples$group == cond.1] > 0)
  r2 <- rowSums(y1$counts[, y1$samples$group == cond.2] > 0)
  keep1 <- which(r1 > 0.3 * ncol(y1$counts[, y1$samples$group == cond.1]))
  keep2 <- which(r2 > 0.3 * ncol(y1$counts[, y1$samples$group == cond.2]))
  keep <- unique(c(keep1, keep2))
  if (length(keep) < 2L) .br_stop("too few genes after filter")
  y1 <- y1[keep, , keep.lib.sizes = FALSE]

  f1 <- factor(desi1$Condition)
  f2 <- factor(desi1$Chemistry)
  f3 <- factor(desi1$Sex)
  f4 <- factor(desi1$Race)
  f5 <- scale(as.numeric(as.character(desi1$BMI)), scale = TRUE)
  f7 <- scale(as.numeric(as.character(desi1$Age)), scale = TRUE)

  # The authors rename columns positionally; verify that this is correct.
  conds <- sort(c(cond.1, cond.2))
  if (!identical(levels(f1), conds) ||
      !identical(levels(f2), .BR_LEVELS$Chemistry) ||
      !identical(levels(f3), .BR_LEVELS$Sex) ||
      !identical(levels(f4), .BR_LEVELS$Race)) {
    .br_stop("factor levels differ from those assumed by the positional renaming")
  }
  designC <- stats::model.matrix(~0 + f1 + f2 + f3 + f4 + f5 + f7)
  expected_raw <- c("f1ND", "f1T2D", "f2V3", "f3M", "f4H", "f4W", "f5", "f7")
  if (!identical(colnames(designC), expected_raw)) .br_stop("unexpected design columns")
  colnames(designC) <- c(conds[1], conds[2], "V3", "Male", "Hispanic", "White",
                         "BMI", "Age")
  if (qr(designC)$rank < ncol(designC)) .br_stop("design not full rank")

  y1 <- edgeR::calcNormFactors(y1)
  y1 <- edgeR::estimateDisp(y1, designC)
  fit <- edgeR::glmFit(y1, designC)
  contrast <- c(-1, 1, rep(0, (ncol(designC) - 2)))
  fit1 <- edgeR::glmLRT(fit, contrast = contrast)

  # Sign check: logFC must equal (T2D - ND coefficient) / log(2).
  b <- fit$coefficients
  chk <- (b[, "T2D"] - b[, "ND"]) / log(2)
  if (!isTRUE(all.equal(unname(fit1$table$logFC), unname(chk), tolerance = 1e-6))) {
    .br_stop("contrast sign check failed")
  }
  res1 <- data.frame(edgeR::topTags(fit1, n = nrow(fit1$counts)),
                     Comp = paste(conds[2], "-", conds[1]))
  list(table = res1, design = designC, n = n, n_keep = length(keep),
       n_genes_in = nrow(y$counts), keep_order = rownames(y1$counts))
}

#' Output table: gene, log2fc, p_value, fdr, selected.
br_output <- function(res) {
  t <- res$table
  data.frame(gene = rownames(t), log2fc = t$logFC, p_value = t$PValue,
             fdr = t$FDR,
             selected = abs(t$logFC) >= .BR_LFC & t$FDR <= .BR_FDR,
             stringsAsFactors = FALSE, row.names = NULL)
}

br_main <- function(args) {
  if (length(args) != 3L) {
    .br_stop("usage: bandesh_refit.R PATH_BetaPseudobulk.rds EXPECTED_EDGER_VERSION NEWDIR")
  }
  path <- args[1]
  want <- args[2]
  outdir <- args[3]
  if (!file.exists(path) || dir.exists(path)) .br_stop("input file not found")
  if (file.exists(outdir)) .br_stop("output directory exists; refusing to overwrite")
  got <- as.character(utils::packageVersion("edgeR"))
  if (!identical(got, want)) .br_stop(sprintf("edgeR %s != expected %s", got, want))
  h <- br_sha256(path)
  if (!identical(h, .BR_SHA256)) .br_stop("input SHA256 mismatch; not deserialising")

  data <- br_validate(readRDS(path))
  data <- br_validate(list(Counts = data$Counts, Design = data$Design))
  res <- br_edger_fun(data)
  out <- br_output(res)

  old <- Sys.umask("077")
  on.exit(Sys.umask(old), add = TRUE)
  if (!dir.create(outdir, recursive = FALSE, mode = "0700")) .br_stop("cannot create output dir")
  tsv <- file.path(outdir, "refit.tsv")
  utils::write.table(out, tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  t <- out
  lines <- c(
    "Bandesh et al. beta ND vs T2D edgeR refit (edgeR_fun transcription)",
    "Source: Zenodo 10.5281/zenodo.14656366 functions.R:226-271, CC BY 4.0",
    paste("utc:", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
    paste("input_sha256:", h),
    paste("refit_tsv_sha256:", br_sha256(tsv)),
    paste("edgeR:", got),
    paste("donors ND/T2D:", res$n[["ND"]], res$n[["T2D"]]),
    paste("genes_in:", res$n_genes_in, "genes_kept:", res$n_keep),
    paste("design_columns:", paste(colnames(res$design), collapse = ",")),
    "contrast: T2D - ND (c(-1,1,0,...)); sign verified against coefficients",
    "test: glmLRT after calcNormFactors(TMM), estimateDisp, glmFit; BH via topTags",
    sprintf("selected (|log2fc|>=0.585 & FDR<=0.05): %d (up %d, down %d)",
            sum(t$selected), sum(t$selected & t$log2fc > 0),
            sum(t$selected & t$log2fc < 0)),
    sprintf("strict (|log2fc|>0.585 & FDR<0.05): %d",
            sum(abs(t$log2fc) > .BR_LFC & t$fdr < .BR_FDR)),
    sprintf("FDR<=0.05: %d; FDR<0.05: %d", sum(t$fdr <= .BR_FDR), sum(t$fdr < .BR_FDR)),
    "", "sessionInfo:", utils::capture.output(utils::sessionInfo())
  )
  writeLines(lines, file.path(outdir, "manifest.txt"))
  message("done: ", nrow(out), " genes, ", sum(out$selected), " selected")
  invisible(out)
}

if (sys.nframe() == 0L) br_main(commandArgs(trailingOnly = TRUE))

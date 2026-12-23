# Replicell AD v1 donor-level fit (protocols/ad.md, "Test" section).
#
# Usage: Rscript --vanilla stats/ad_fit.R PREPARED_DIR OUTPUT_TSV
# PREPARED_DIR holds counts.tsv, donors.tsv, signature.tsv. Writes one
# aggregate TSV (5 rows), refuses to overwrite, mode 0600. Sources score.R
# unchanged for TMM / log2 CPM (prior.count 2) / up-minus-down score.
# HC3 via sandwich::vcovHC(fit, type = "HC3"); t reference with the OLS
# residual df (?sandwich::vcovHC, ?stats::lm, ?stats::qt).

.ad_stop <- function(...) stop(paste0(...), call. = FALSE)

.script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) dirname(normalizePath(f)) else "stats"
}
if (!exists("signature_score", mode = "function")) {
  source(file.path(.script_dir(), "R", "score.R"))
}

AD_HIGHER <- c("High", "Intermediate")
AD_LOWER <- c("Low", "Not AD")
AD_DONOR_COLS <- c("pseudonym", "adnc", "age", "sex", "pmi", "n_cells")
AD_SIG_COLS <- c("stable_ensg", "direction", "exact")
AD_OUT_COLS <- c("analysis", "n_case", "n_control", "estimate", "se", "df",
                 "p_value", "ci_low", "ci_high", "loo_n", "loo_min",
                 "loo_max")
AD_FORMULAS <- list(
  full = score ~ group + age + sex + pmi,
  no_pmi = score ~ group + age + sex,
  unadjusted = score ~ group
)

.read_tsv <- function(path) {
  if (!file.exists(path)) .ad_stop("missing file: ", path)
  utils::read.delim(path, sep = "\t", quote = "", check.names = FALSE,
                    colClasses = "character", na.strings = character(0))
}

#' Read and validate the prepared inputs; returns list(counts, donors, sig).
ad_read_inputs <- function(dir, expect_case = 59L, expect_control = 21L) {
  cdf <- .read_tsv(file.path(dir, "counts.tsv"))
  donors <- .read_tsv(file.path(dir, "donors.tsv"))
  sig <- .read_tsv(file.path(dir, "signature.tsv"))
  if (!identical(names(donors), AD_DONOR_COLS)) .ad_stop("donors.tsv columns")
  if (!identical(names(sig), AD_SIG_COLS)) .ad_stop("signature.tsv columns")
  if (names(cdf)[1L] != "stable_ensg") .ad_stop("counts.tsv first column")
  ids <- names(cdf)[-1L]
  if (!identical(ids, donors$pseudonym)) .ad_stop("donor keys/order differ")
  if (anyDuplicated(ids) || !all(grepl("^D[0-9]{3}$", ids))) {
    .ad_stop("bad donor pseudonyms")
  }
  genes <- cdf$stable_ensg
  if (anyDuplicated(genes) || !all(grepl("^ENSG[0-9]{11}$", genes))) {
    .ad_stop("bad gene IDs")
  }
  raw <- as.matrix(cdf[, -1L, drop = FALSE])
  if (!all(grepl("^[0-9]+$", raw))) .ad_stop("counts not nonnegative ints")
  counts <- matrix(as.numeric(raw), nrow(raw), dimnames = list(genes, ids))
  if (any(colSums(counts) <= 0)) .ad_stop("empty library")
  if (!all(donors$adnc %in% c(AD_HIGHER, AD_LOWER))) .ad_stop("bad adnc")
  for (v in c("age", "sex", "pmi")) {
    if (any(is.na(donors[[v]]) | !nzchar(donors[[v]]))) .ad_stop("empty ", v)
  }
  nc <- suppressWarnings(as.integer(donors$n_cells))
  if (anyNA(nc) || any(nc < 1L)) .ad_stop("bad n_cells")
  n_case <- sum(donors$adnc %in% AD_HIGHER)
  n_ctrl <- sum(donors$adnc %in% AD_LOWER)
  if (!is.null(expect_case) &&
      (n_case != expect_case || n_ctrl != expect_control)) {
    .ad_stop("donor counts ", n_case, "+", n_ctrl)
  }
  if (anyDuplicated(sig$stable_ensg) || !all(sig$stable_ensg %in% genes)) {
    .ad_stop("signature genes duplicated or not in counts")
  }
  if (!all(sig$direction %in% c("up", "down"))) .ad_stop("bad direction")
  if (!all(sig$exact %in% c("TRUE", "FALSE"))) .ad_stop("bad exact")
  sig$exact <- sig$exact == "TRUE"
  list(counts = counts, donors = donors, sig = sig)
}

.design_data <- function(donors, score) {
  data.frame(score = unname(score),
             group = as.numeric(donors$adnc %in% AD_HIGHER),
             age = factor(donors$age), sex = factor(donors$sex),
             pmi = factor(donors$pmi), stringsAsFactors = FALSE)
}

#' OLS with HC3 SE for the group coefficient; validates rank, df, leverage.
ad_fit_one <- function(counts, donors, sig, formula) {
  up <- sig$stable_ensg[sig$direction == "up"]
  down <- sig$stable_ensg[sig$direction == "down"]
  if (!length(up) || !length(down)) .ad_stop("empty signature arm")
  s <- signature_score(counts, up, down)
  d <- .design_data(donors, s)
  if (length(unique(d$group)) != 2L) .ad_stop("group not estimable")
  fit <- stats::lm(formula, data = d)
  X <- stats::model.matrix(fit)
  if (qr(X)$rank != ncol(X) || anyNA(stats::coef(fit))) {
    .ad_stop("design not full rank")
  }
  df <- fit$df.residual
  if (df < 1L) .ad_stop("no residual df")
  if (any(stats::hatvalues(fit) > 1 - 1e-8)) .ad_stop("leverage of one")
  V <- sandwich::vcovHC(fit, type = "HC3")
  est <- unname(stats::coef(fit)["group"])
  se <- sqrt(V["group", "group"])
  if (!is.finite(est) || !is.finite(se) || se <= 0) .ad_stop("bad estimate")
  q <- stats::qt(0.975, df)
  list(estimate = est, se = se, df = df,
       p_value = 2 * stats::pt(-abs(est / se), df),
       ci_low = est - q * se, ci_high = est + q * se,
       n_case = sum(d$group == 1), n_control = sum(d$group == 0))
}

.row <- function(name, r, loo = c(NA, NA, NA)) {
  data.frame(analysis = name, n_case = r$n_case, n_control = r$n_control,
             estimate = r$estimate, se = r$se, df = r$df,
             p_value = r$p_value, ci_low = r$ci_low, ci_high = r$ci_high,
             loo_n = loo[1], loo_min = loo[2], loo_max = loo[3],
             stringsAsFactors = FALSE)
}

#' All five analyses. Leave-one-out refits (TMM recomputed) on primary only.
ad_analyses <- function(inp, expect_df = 73L, expect_high = c(39L, 21L)) {
  cn <- inp$counts; dn <- inp$donors; sg <- inp$sig
  prim <- ad_fit_one(cn, dn, sg, AD_FORMULAS$full)
  if (!is.null(expect_df) && prim$df != expect_df) {
    .ad_stop("primary residual df ", prim$df, " != ", expect_df)
  }
  loo <- vapply(seq_len(ncol(cn)), function(i) {
    ad_fit_one(cn[, -i, drop = FALSE], dn[-i, , drop = FALSE], sg,
               AD_FORMULAS$full)$estimate
  }, numeric(1))
  if (length(loo) != ncol(cn) || any(!is.finite(loo))) .ad_stop("LOO failed")
  ex <- sg[sg$exact, , drop = FALSE]
  keep <- dn$adnc != "Intermediate"
  hi <- ad_fit_one(cn[, keep, drop = FALSE], dn[keep, , drop = FALSE], sg,
                   AD_FORMULAS$full)
  if (!is.null(expect_high) &&
      (hi$n_case != expect_high[1] || hi$n_control != expect_high[2])) {
    .ad_stop("high_only counts ", hi$n_case, "+", hi$n_control)
  }
  rbind(
    .row("primary", prim, c(length(loo), min(loo), max(loo))),
    .row("exact33", ad_fit_one(cn, dn, ex, AD_FORMULAS$full)),
    .row("no_pmi", ad_fit_one(cn, dn, sg, AD_FORMULAS$no_pmi)),
    .row("unadjusted", ad_fit_one(cn, dn, sg, AD_FORMULAS$unadjusted)),
    .row("high_only", hi)
  )
}

ad_write <- function(res, out) {
  if (file.exists(out)) .ad_stop("refusing to overwrite ", out)
  if (!dir.exists(dirname(out))) .ad_stop("output directory missing")
  stopifnot(identical(names(res), AD_OUT_COLS))
  old <- Sys.umask("077"); on.exit(Sys.umask(old))
  fmt <- res
  num <- vapply(fmt, is.numeric, logical(1))
  fmt[num] <- lapply(fmt[num], function(x) ifelse(is.na(x), "NA",
                                                  sprintf("%.17g", x)))
  utils::write.table(fmt, out, sep = "\t", quote = FALSE, row.names = FALSE)
  Sys.chmod(out, "0600")
  invisible(out)
}

ad_main <- function(args) {
  if (length(args) != 2L) .ad_stop("usage: ad_fit.R PREPARED_DIR OUTPUT_TSV")
  repo <- normalizePath(file.path(.script_dir(), ".."))
  out_dir <- normalizePath(dirname(args[2]), mustWork = TRUE)
  if (startsWith(paste0(out_dir, "/"), paste0(repo, "/"))) {
    .ad_stop("output must be outside the repository")
  }
  if (file.exists(args[2])) .ad_stop("refusing to overwrite ", args[2])
  ad_write(ad_analyses(ad_read_inputs(args[1])), args[2])
}

if (sys.nframe() == 0L) ad_main(commandArgs(trailingOnly = TRUE))

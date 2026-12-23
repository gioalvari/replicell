# Prespecified sensitivity analyses (STUDY_PROTOCOL.md section 8).
#
# Source stats/R/score.R and stats/R/model.R first. The primary functions are
# reused unchanged: primary_check calls signature_score() and fit_signature();
# every other row recomputes TMM with signature_logcpm() on its own donor set
# and fits the same OLS + HC3 model (sandwich::vcovHC type "HC3"), centred age,
# sex and chemistry, two-sided t with df = n - rank. Secondary designs that are
# not estimable are reported as "unavailable"; any other problem is an error.
# No output row and no error message contains a donor or gene identifier.

.SENS_COLUMNS <- c("analysis", "status", "n_nd", "n_t2d", "estimate", "se",
                   "df", "p_value", "ci_low", "ci_high", "conclusion")
.SENS_MAP_COLUMNS <- c("source_symbol", "direction", "stable_ensg",
                       "target_feature_name", "gencode_versions", "match_type",
                       "include_primary", "include_exact66")
.SENS_TOL <- 1e-8

.sens_stop <- function(msg) stop(paste0("run_sensitivities: ", msg), call. = FALSE)

# Signal for a design that cannot be estimated (caught only for secondary rows).
.sens_unavailable <- function() {
  stop(structure(class = c("sens_unavailable", "error", "condition"),
                 list(message = "not estimable", call = NULL)))
}

.sens_mapping <- function(mapping, genes) {
  if (!is.data.frame(mapping) || !identical(names(mapping), .SENS_MAP_COLUMNS)) {
    .sens_stop("mapping must be a data.frame with the manifest columns")
  }
  for (col in .SENS_MAP_COLUMNS) {
    if (!is.character(mapping[[col]]) || anyNA(mapping[[col]])) {
      .sens_stop("mapping columns must be character without NA")
    }
  }
  dir <- mapping$direction
  ensg <- mapping$stable_ensg
  if (!all(dir %in% c("up", "down"))) .sens_stop("invalid mapping direction")
  if (!all(mapping$include_primary %in% c("0", "1")) ||
      !all(mapping$include_exact66 %in% c("0", "1"))) {
    .sens_stop("include flags must be '0' or '1'")
  }
  if (anyDuplicated(ensg) || anyDuplicated(mapping$source_symbol)) {
    .sens_stop("duplicate mapping keys")
  }
  arm <- function(flag, d) ensg[mapping[[flag]] == "1" & dir == d]
  sets <- list(primary = list(up = arm("include_primary", "up"),
                              down = arm("include_primary", "down")),
               exact66 = list(up = arm("include_exact66", "up"),
                              down = arm("include_exact66", "down")))
  if (length(sets$primary$up) != 58L || length(sets$primary$down) != 20L) {
    .sens_stop("primary set must be 58 up and 20 down")
  }
  if (length(sets$exact66$up) != 50L || length(sets$exact66$down) != 16L) {
    .sens_stop("exact66 set must be 50 up and 16 down")
  }
  if (!all(unlist(sets) %in% genes)) .sens_stop("mapped gene missing from counts")
  sets
}

.sens_donors <- function(donors, ids) {
  if (!is.data.frame(donors)) .sens_stop("donors must be a data.frame")
  need <- c("pseudonym", "bmi_ev1", "bmi_h5ad", "common_center")
  if (!all(need %in% names(donors))) .sens_stop("donors lack required columns")
  pid <- donors$pseudonym
  if (!is.character(pid) || anyNA(pid) || anyDuplicated(pid)) {
    .sens_stop("pseudonyms must be unique character values")
  }
  if (length(pid) != length(ids) || !setequal(pid, ids)) {
    .sens_stop("donor pseudonyms do not match count columns")
  }
  for (col in c("bmi_ev1", "bmi_h5ad")) {
    v <- donors[[col]]
    if (!is.numeric(v) || !is.null(dim(v)) || any(!is.finite(v))) {
      .sens_stop(sprintf("column '%s' must be finite numeric", col))
    }
  }
  cc <- donors$common_center
  if (!is.logical(cc) || anyNA(cc)) .sens_stop("common_center must be logical without NA")
  # Explicit join: donor rows in count-column order.
  out <- donors[match(ids, pid), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Same model as fit_signature without the fixed 17/17 and df = 29 guards.
#
# `expected` is the sign of the effect the signature predicts for this score
# (+1, or -1 for the down arm on its natural scale). The conclusion states
# agreement with that direction, not the raw sign: "supported" means the CI lies
# entirely on the expected side, "opposite" entirely on the other side.
# Estimates, CI, p and df are never flipped.
.sens_fit <- function(y, d, extra = NULL, expected = 1) {
  age <- d$age
  X <- cbind(intercept = 1, t2d = as.numeric(d$diagnosis == "T2D"),
             age_c = age - mean(age), male = as.numeric(d$sex == "male"),
             v3 = as.numeric(d$chemistry == "v3"))
  if (!is.null(extra)) X <- cbind(X, extra = extra - mean(extra))
  n <- nrow(X)
  rk <- qr(X)$rank
  if (rk < ncol(X) || n - rk < 1L) .sens_unavailable()
  fit <- stats::lm(y ~ 0 + X)
  h <- stats::hatvalues(fit)
  rss <- sum(stats::residuals(fit)^2)
  if (any(h >= 1 - .SENS_TOL) ||
      !(sqrt(rss) > .SENS_TOL * sqrt(sum(y^2)))) .sens_unavailable()
  V <- sandwich::vcovHC(fit, type = "HC3")
  est <- unname(stats::coef(fit)[2L])
  se <- sqrt(V[2L, 2L])
  if (!is.finite(est) || !is.finite(se) || se <= 0) .sens_unavailable()
  df <- n - rk
  q <- stats::qt(0.975, df = df)
  lo <- est - q * se
  hi <- est + q * se
  pos <- lo > 0
  neg <- hi < 0
  conclusion <- if (!pos && !neg) "inconclusive" else
    if ((pos && expected > 0) || (neg && expected < 0)) "supported" else "opposite"
  list(estimate = est, se = se, df = df,
       p_value = 2 * stats::pt(abs(est / se), df = df, lower.tail = FALSE),
       ci_low = lo, ci_high = hi, conclusion = conclusion)
}

.sens_row <- function(name, d, res) {
  na <- is.null(res)
  data.frame(analysis = name, status = if (na) "unavailable" else "ok",
             n_nd = sum(d$diagnosis == "ND"), n_t2d = sum(d$diagnosis == "T2D"),
             estimate = if (na) NA_real_ else res$estimate,
             se = if (na) NA_real_ else res$se,
             df = if (na) NA_real_ else as.numeric(res$df),
             p_value = if (na) NA_real_ else res$p_value,
             ci_low = if (na) NA_real_ else res$ci_low,
             ci_high = if (na) NA_real_ else res$ci_high,
             conclusion = if (na) NA_character_ else res$conclusion,
             stringsAsFactors = FALSE)
}

# Secondary analysis on a donor subset: TMM recomputed, unavailable if not estimable.
.sens_secondary <- function(name, counts, d, keep, up, down, arm = "both", extra = NULL) {
  ds <- d[keep, , drop = FALSE]
  res <- tryCatch({
    if (sum(keep) < 2L) .sens_unavailable()
    lc <- signature_logcpm(counts[, keep, drop = FALSE])
    mu <- colMeans(lc[up, , drop = FALSE])
    md <- colMeans(lc[down, , drop = FALSE])
    y <- unname(switch(arm, both = mu - md, up = mu, down = md))
    if (any(!is.finite(y))) .sens_stop("non-finite score")
    .sens_fit(y, ds, if (is.null(extra)) NULL else extra[keep],
              expected = if (arm == "down") -1 else 1)
  }, sens_unavailable = function(e) NULL)
  .sens_row(name, ds, res)
}

#' Run the prespecified sensitivity analyses.
#'
#' @param counts Numeric matrix, genes x donors, as for signature_score().
#' @param donors data.frame with the fit_signature() fields plus numeric
#'   bmi_ev1, bmi_h5ad and logical common_center.
#' @param mapping data.frame with the FEATURE_MAPPING.tsv columns (character).
#' @return data.frame with columns .SENS_COLUMNS; LOO rows sorted by estimate.
run_sensitivities <- function(counts, donors, mapping) {
  if (!is.matrix(counts) || is.null(colnames(counts)) || is.null(rownames(counts))) {
    .sens_stop("counts must be a matrix with dimnames")
  }
  sets <- .sens_mapping(mapping, rownames(counts))
  d <- .sens_donors(donors, colnames(counts))
  up <- sets$primary$up
  down <- sets$primary$down

  # Primary check: original functions and guards, unchanged.
  prim <- fit_signature(signature_score(counts, up, down), d)
  all_k <- rep(TRUE, ncol(counts))
  rows <- list(
    .sens_row("primary_check", d, prim),
    .sens_secondary("exact66", counts, d, all_k, sets$exact66$up, sets$exact66$down),
    .sens_secondary("bmi_ev1", counts, d, all_k, up, down, extra = d$bmi_ev1),
    .sens_secondary("bmi_h5ad", counts, d, all_k, up, down, extra = d$bmi_h5ad),
    .sens_secondary("common_centers", counts, d, d$common_center, up, down),
    .sens_secondary("up_only", counts, d, all_k, up, down, arm = "up"),
    .sens_secondary("down_only", counts, d, all_k, up, down, arm = "down")
  )
  loo <- lapply(seq_len(ncol(counts)), function(j) {
    .sens_secondary("loo", counts, d, seq_len(ncol(counts)) != j, up, down)
  })
  loo <- do.call(rbind, loo)
  loo <- loo[order(loo$estimate, na.last = TRUE), , drop = FALSE]
  out <- do.call(rbind, c(rows, list(loo)))
  rownames(out) <- NULL
  out[, .SENS_COLUMNS]
}

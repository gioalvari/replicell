# Primary donor-level model (STUDY_PROTOCOL.md sections 5-7).
#
# OLS: score ~ intercept + T2D (ref ND) + centred age + sex + chemistry,
# HC3 standard errors, t reference with n - p = 29 df, two-sided 95% CI.
#
# References (official documentation):
# - stats::lm, stats::qt, stats::pt: R base manual,
#   https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html
# - sandwich::vcovHC(type = "HC3"): Zeileis (2004) JSS 11(10),
#   https://cran.r-project.org/package=sandwich (vignette "sandwich"),
#   HC3 omega_i = e_i^2 / (1 - h_i)^2 (MacKinnon & White 1985).
#
# The design matrix is built explicitly from validated values; no
# user-supplied text ever reaches a formula. Error messages never echo
# individual donor values.

.FS_N_PER_GROUP <- 17L
.FS_DF <- 29L
.FS_LEVEL <- 0.95
.FS_REQUIRED <- c("pseudonym", "diagnosis", "age", "sex", "chemistry")
.FS_LEV_TOL <- 1e-8

.FS_RES_TOL <- 1e-8

.fs_stop <- function(msg) stop(paste0("fit_signature: ", msg), call. = FALSE)

# Reject matrix, data.frame and list columns.
.fs_shape <- function(x, name) {
  if (!is.atomic(x) || !is.null(dim(x))) {
    .fs_stop(sprintf("column '%s' must be a plain vector", name))
  }
}

.fs_chr <- function(x, name) {
  .fs_shape(x, name)
  if (is.factor(x)) x <- as.character(x)
  if (!is.character(x)) .fs_stop(sprintf("column '%s' must be character", name))
  if (anyNA(x) || any(!nzchar(x))) .fs_stop(sprintf("missing values in '%s'", name))
  x
}

.fs_levels <- function(x, name, allowed) {
  x <- .fs_chr(x, name)
  if (!all(x %in% allowed)) {
    .fs_stop(sprintf("unknown values in '%s' (allowed: %s)", name,
                     paste(allowed, collapse = "/")))
  }
  x
}

# Validate inputs and return a donor-ordered list(y, X).
.fs_design <- function(scores, donors) {
  if (!is.numeric(scores) || !is.null(dim(scores))) .fs_stop("scores must be a numeric vector")
  ids <- names(scores)
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids))) .fs_stop("scores must be fully named")
  if (anyDuplicated(ids)) .fs_stop("duplicate score names")
  if (any(!is.finite(scores))) .fs_stop("non-finite scores")

  if (!is.data.frame(donors)) .fs_stop("donors must be a data.frame")
  miss <- setdiff(.FS_REQUIRED, names(donors))
  if (length(miss)) .fs_stop(paste("missing columns:", paste(miss, collapse = ", ")))
  if (anyDuplicated(names(donors))) .fs_stop("duplicate column names")

  pid <- .fs_chr(donors$pseudonym, "pseudonym")
  if (anyDuplicated(pid)) .fs_stop("duplicate donor pseudonyms")
  dx_raw <- .fs_chr(donors$diagnosis, "diagnosis")
  if (any(dx_raw == "PD")) .fs_stop("prediabetic (PD) donors must be excluded upstream")
  dx <- .fs_levels(dx_raw, "diagnosis", c("T2D", "ND"))
  sex <- .fs_levels(donors$sex, "sex", c("female", "male"))
  chem <- .fs_levels(donors$chemistry, "chemistry", c("v2", "v3"))
  age <- donors$age
  .fs_shape(age, "age")
  if (!is.numeric(age) || any(!is.finite(age))) .fs_stop("age must be finite numeric")

  if (length(ids) != length(pid) || !setequal(ids, pid)) {
    .fs_stop("donor IDs in scores and donors do not match")
  }
  if (sum(dx == "T2D") != .FS_N_PER_GROUP || sum(dx == "ND") != .FS_N_PER_GROUP) {
    .fs_stop("expected exactly 17 T2D and 17 ND donors")
  }

  # Explicit join: order donor rows by score names.
  idx <- match(ids, pid)
  y <- unname(as.numeric(scores))
  age_o <- as.numeric(age[idx])
  X <- cbind(
    intercept = 1,
    t2d = as.numeric(dx[idx] == "T2D"),
    age_c = age_o - mean(age_o),
    male = as.numeric(sex[idx] == "male"),
    v3 = as.numeric(chem[idx] == "v3")
  )
  if (qr(X)$rank < ncol(X)) .fs_stop("design matrix is not full rank")
  if (nrow(X) - ncol(X) != .FS_DF) .fs_stop("unexpected residual df")
  list(y = y, X = X)
}

#' Fit the primary signature model.
#'
#' @param scores Finite numeric vector named by donor pseudonym.
#' @param donors data.frame with pseudonym, diagnosis (T2D/ND), age,
#'   sex (female/male), chemistry (v2/v3); extra columns are ignored.
#' @return Named list: estimate, se, df, p_value, ci_low, ci_high,
#'   conclusion ("supported", "opposite", "inconclusive").
fit_signature <- function(scores, donors) {
  d <- .fs_design(scores, donors)
  X <- d$X
  y <- d$y

  fit <- stats::lm(y ~ 0 + X)
  b <- stats::coef(fit)
  if (any(!is.finite(b))) .fs_stop("non-estimable coefficients")
  h <- stats::hatvalues(fit)
  if (any(!is.finite(h)) || any(h >= 1 - .FS_LEV_TOL)) {
    .fs_stop("leverage of 1: HC3 undefined")
  }

  # Residual variance must be finite and clearly positive: a constant or
  # perfectly fitted response would otherwise give a spurious HC3 result.
  e <- stats::residuals(fit)
  rss <- sum(e^2)
  if (!is.finite(rss) || !(sqrt(rss) > .FS_RES_TOL * sqrt(sum(y^2)))) {
    .fs_stop("residual variance is zero or numerically degenerate")
  }

  if (!requireNamespace("sandwich", quietly = TRUE)) {
    .fs_stop("package 'sandwich' is required for HC3 inference")
  }
  V <- sandwich::vcovHC(fit, type = "HC3")
  j <- 2L # t2d column
  est <- unname(b[j])
  se <- sqrt(unname(V[j, j]))
  if (!is.finite(est) || !is.finite(se) || se <= 0) .fs_stop("ill-defined HC3 standard error")

  df <- .FS_DF
  tval <- est / se
  p <- 2 * stats::pt(abs(tval), df = df, lower.tail = FALSE)
  q <- stats::qt(1 - (1 - .FS_LEVEL) / 2, df = df)
  lo <- est - q * se
  hi <- est + q * se
  if (!all(is.finite(c(p, lo, hi)))) .fs_stop("ill-defined inference")

  conclusion <- if (lo > 0) "supported" else if (hi < 0) "opposite" else "inconclusive"
  list(estimate = est, se = se, df = df, p_value = p,
       ci_low = lo, ci_high = hi, conclusion = conclusion)
}

# Workbench v0.3 robustness diagnostics (docs/robustness-contract.md).
#
# Requires wb_core()/wb_fail() from stats/workbench.R and signature_score()
# from stats/R/score.R. Every refit reuses the v0.2 guards (rank, df >= 3,
# leverage, degenerate scores/residuals, finite HC3), the same TMM/score and
# HC3 + residual-t interval. Failures of a single variant or deletion are
# caught and reported as unavailable; nothing donor-level is returned.
#
# Planning (design only, ?stats::pt with ncp): under homoskedastic Gaussian
# errors, the case coefficient has SE sigma * s with
# s^2 = [(X'X)^-1]_case,case = 1 / ||residual of case on other columns||^2
# (Frisch-Waugh-Lovell), computed with a QR residual (?qr.resid) rather than
# an explicit inverse. Power(d) = P(|T| > t_{.975,df}), T ~ t(df, ncp = d/s).

WB_LOO_BUDGET <- 6e7
WB_LOO_MIN_ARM <- 3L

wb_try_fit <- function(score, X) {
  f <- tryCatch(wb_core(score, X), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  v <- c(f$estimate, f$ci_low, f$ci_high)
  if (length(v) != 3L || any(!is.finite(v))) return(NULL)
  f
}

wb_variants <- function(score, case, cov) {
  k <- ncol(cov)
  if (k == 0L) return(list())
  sets <- c(list(integer(0)), if (k >= 2L) lapply(seq_len(k), function(j) setdiff(seq_len(k), j)))
  kinds <- c("unadjusted", rep("omit", length(sets) - 1L))
  lapply(seq_along(sets), function(i) {
    X <- cbind("(Intercept)" = 1, case = case, cov[, sets[[i]], drop = FALSE])
    f <- wb_try_fit(score, X)
    list(kind = kinds[i], index = i - 1L, status = if (is.null(f)) "unavailable" else "ok",
         estimate = if (is.null(f)) NA_real_ else f$estimate,
         ci_low = if (is.null(f)) NA_real_ else f$ci_low,
         ci_high = if (is.null(f)) NA_real_ else f$ci_high)
  })
}

wb_loo <- function(d, primary_est) {
  n <- ncol(d$counts)
  out <- list(status = "budget", total = n, valid = 0L, flips = 0L,
              min = NA_real_, max = NA_real_)
  if (as.numeric(nrow(d$counts)) * n * n > WB_LOO_BUDGET) return(out)
  X <- cbind("(Intercept)" = 1, case = d$case, d$cov)
  est <- vapply(seq_len(n), function(i) {
    keep <- seq_len(n)[-i]
    cs <- d$case[keep]
    if (sum(cs) < WB_LOO_MIN_ARM || sum(1 - cs) < WB_LOO_MIN_ARM) return(NA_real_)
    s <- tryCatch(signature_score(d$counts[, keep, drop = FALSE], d$up, d$down),
                  error = function(e) NULL)
    if (is.null(s) || length(s) != length(keep) || any(!is.finite(s))) return(NA_real_)
    f <- wb_try_fit(unname(s), X[keep, , drop = FALSE])
    if (is.null(f)) NA_real_ else f$estimate
  }, numeric(1))
  ok <- is.finite(est)
  out$valid <- sum(ok)
  out$flips <- sum(ok & sign(est) * sign(primary_est) < 0)
  out$status <- if (all(ok)) "complete" else if (any(ok)) "partial" else "unavailable"
  if (any(ok)) { out$min <- min(est[ok]); out$max <- max(est[ok]) }
  out
}

wb_design_s <- function(X) {
  j <- which(colnames(X) == "case")
  other <- X[, -j, drop = FALSE]
  r <- qr.resid(qr(other), X[, j])
  ss <- sum(r^2)
  if (!is.finite(ss) || ss <= 0) wb_fail("planning design degenerate")
  1 / sqrt(ss)
}

wb_power <- function(d, s, df) {
  q <- stats::qt(0.975, df)
  ncp <- d / s
  stats::pt(q, df, ncp = ncp, lower.tail = FALSE) + stats::pt(-q, df, ncp = ncp)
}

wb_planning <- function(X) {
  df <- nrow(X) - ncol(X)
  s <- wb_design_s(X)
  hi <- 1
  while (wb_power(hi, s, df) < 0.8) {
    hi <- hi * 2
    if (hi > 1e6) wb_fail("planning failed")
  }
  mde <- stats::uniroot(function(x) wb_power(x, s, df) - 0.8, c(0, hi),
                        tol = 1e-13)$root
  p <- vapply(c(0.2, 0.5, 0.8), wb_power, numeric(1), s = s, df = df)
  v <- c(mde, p)
  if (any(!is.finite(v)) || any(p < 0 | p > 1)) wb_fail("planning failed")
  list(mde80 = mde, power_small = p[1], power_medium = p[2], power_large = p[3])
}

wb_robustness <- function(d, primary) {
  score <- tryCatch(signature_score(d$counts, d$up, d$down),
                    error = function(e) wb_fail("scoring failed"))
  X <- cbind("(Intercept)" = 1, case = d$case, d$cov)
  list(variants = wb_variants(unname(score), d$case, d$cov),
       loo = wb_loo(d, primary$estimate),
       planning = wb_planning(X))
}

wb_robustness_lines <- function(rb) {
  num <- function(x) if (is.na(x)) "NA" else sprintf("%.17g", x)
  row <- function(...) paste(c(...), collapse = "\t")
  lines <- c(row("kind", "index", "status", "a", "b", "c", "d", "e"))
  for (v in rb$variants)
    lines <- c(lines, row(v$kind, v$index, v$status, num(v$estimate),
                          num(v$ci_low), num(v$ci_high), "NA", "NA"))
  l <- rb$loo
  lines <- c(lines, row("loo", 0L, l$status, l$total, l$valid, l$flips,
                        num(l$min), num(l$max)))
  p <- rb$planning
  c(lines, row("planning", 0L, "ok", num(p$mde80), num(p$power_small),
               num(p$power_medium), num(p$power_large), "NA"))
}

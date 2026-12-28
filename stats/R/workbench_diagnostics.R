# v0.7 diagnostics (docs/diagnostics-contract.md): matched random gene sets and
# cell/depth balance. Never changes the primary fit. Requires wb_read(),
# wb_fail(), wb_core() and wb_try_fit(), and signature_logcpm().
#
# Random sets: the score depends on the signature only after TMM/log-CPM, so
# one log-CPM matrix serves every set. HC2 for many responses with a common
# design (White/MacKinnon form, ?sandwich::vcovHC): with a = case row of
# (X'X)^-1 X', est = a'y and var = sum(a^2 e^2 / (1 - h)). Tests check it
# against the lm/vcovHC primary fit.

WB_NULL_SETS <- 2000L
WB_NULL_SEED <- 20261223L
WB_LOW_CELLS <- 50
WB_RATIO_FLAG <- 1.5 # as RATIO_FLAG in src/replicell/workbench/diagnostics.py

# Row indices of matched sets: list(up = genes x sets, down = genes x sets),
# or NULL when a bin cannot supply twice the genes it needs.
wb_null_sets <- function(level, up, down, n_sets) {
  g <- length(level)
  bins <- wb_n_bins(level)
  bin <- wb_bins(level, bins)
  pool <- split(setdiff(seq_len(g), c(up, down)),
                factor(bin[setdiff(seq_len(g), c(up, down))], levels = seq_len(bins)))
  nu <- tabulate(bin[up], bins)
  nd <- tabulate(bin[down], bins)
  if (any(lengths(pool) < 2L * (nu + nd))) return(NULL)
  used <- which(nu + nd > 0L)
  set.seed(WB_NULL_SEED, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  iu <- matrix(0L, length(up), n_sets)
  id <- matrix(0L, length(down), n_sets)
  for (s in seq_len(n_sets)) {
    pu <- 0L; pd <- 0L
    for (b in used) {
      x <- pool[[b]][sample.int(length(pool[[b]]), nu[b] + nd[b])]
      if (nu[b]) { iu[pu + seq_len(nu[b]), s] <- x[seq_len(nu[b])]; pu <- pu + nu[b] }
      if (nd[b]) { id[pd + seq_len(nd[b]), s] <- x[nu[b] + seq_len(nd[b])]; pd <- pd + nd[b] }
    }
  }
  list(up = iu, down = id)
}

# Fit every column of Y: list(estimate, se).
wb_fit_many <- function(Y, X) {
  qrx <- qr(X)
  if (qrx$rank < ncol(X)) wb_fail("rank-deficient design")
  Q <- qr.Q(qrx)
  h <- rowSums(Q^2)
  a <- drop(t(backsolve(qr.R(qrx), t(Q)))[, match("case", colnames(X)[qrx$pivot])])
  E <- Y - Q %*% crossprod(Q, Y)
  list(estimate = drop(crossprod(Y, a)),
       se = sqrt(drop(crossprod(E^2, a^2 / (1 - h)))))
}

wb_no_specificity <- function()
  list(status = "unavailable", n_sets = WB_NULL_SETS, ge = NA, le = NA,
       mean = NA, low = NA, high = NA, pos = NA, neg = NA)

wb_uneven <- function(b) {
  ratio <- b$case / b$control
  ratio >= WB_RATIO_FLAG || ratio <= 1 / WB_RATIO_FLAG || (!is.null(b$low) && b$low > 0)
}

# fit_many: function(score matrix samples x sets) -> list(estimate, se).
# control: score of similar background genes, subtracted from every set; 0 in pairs.
wb_specificity <- function(d, fit_many, df, primary, control = 0) {
  out <- wb_no_specificity()
  lc <- signature_logcpm(d$counts)
  iu <- match(d$up, rownames(lc)); id <- match(d$down, rownames(lc))
  score <- function(u, v)
    colMeans(lc[u, , drop = FALSE]) - colMeans(lc[v, , drop = FALSE]) - control
  own <- fit_many(cbind(score(iu, id)))
  if (abs(own$estimate - primary$estimate) > 1e-8 * max(1, abs(primary$estimate)) ||
      abs(own$se - primary$se) > 1e-8 * max(1, primary$se))
    wb_fail("diagnostic fit disagrees with the primary fit")
  sets <- wb_null_sets(rowMeans(lc), iu, id, WB_NULL_SETS)
  if (is.null(sets)) return(out)
  Y <- vapply(seq_len(WB_NULL_SETS), function(s) score(sets$up[, s], sets$down[, s]),
              numeric(ncol(lc)))
  f <- fit_many(Y)
  if (any(!is.finite(f$estimate)) || any(!is.finite(f$se)) || any(f$se <= 0)) return(out)
  # Uneven cells or depth shift every set alike, and random sets have much
  # smaller SEs than a real signature. Without removing that shared shift the
  # comparison gives false alarms (validation/random-sets/README.md). Between
  # people `control` has removed nearly all of it already.
  shift <- mean(f$estimate)
  t0 <- (primary$estimate - shift) / primary$se
  tc <- (f$estimate - shift) / f$se
  tt <- f$estimate / f$se
  q <- stats::qt(0.975, df)
  ci <- unname(stats::quantile(f$estimate, c(0.025, 0.975)))
  list(status = "ok", n_sets = WB_NULL_SETS, ge = sum(tc >= t0), le = sum(tc <= t0),
       mean = shift, low = ci[1], high = ci[2],
       pos = sum(tt > q), neg = sum(tt < -q))
}

wb_cells <- function(dir, donors) {
  p <- file.path(dir, "cells.tsv")
  if (!file.exists(p)) return(NULL)
  x <- wb_read(p, "cells")
  if (!identical(names(x), c("donor", "cells")) || !identical(x$donor, donors) ||
      any(!grepl("^[1-9][0-9]{0,11}$", x$cells)))
    wb_fail("cells table invalid")
  as.numeric(x$cells)
}

# X = NULL for paired designs (no adjusted refit).
wb_balance <- function(v, case, score, X) {
  f <- NULL
  if (!is.null(X)) {
    z <- log(v)
    f <- wb_try_fit(score, cbind(X, extra = z - mean(z)))
  }
  list(case = stats::median(v[case == 1]), control = stats::median(v[case == 0]),
       low = sum(v < WB_LOW_CELLS),
       status = if (is.null(X)) "not_applicable" else if (is.null(f)) "unavailable" else "ok",
       estimate = if (is.null(f)) NA else f$estimate,
       ci_low = if (is.null(f)) NA else f$ci_low,
       ci_high = if (is.null(f)) NA else f$ci_high)
}

# raw: counts before the paired engine equalised depth; balance describes these.
wb_diagnostics_lines <- function(d, dir, fit_many, df, primary, X, raw = d$counts) {
  control <- if (is.null(X)) 0 else
    wb_control(signature_logcpm(d$counts), d$up, d$down)
  sp <- wb_specificity(d, fit_many, df, primary, control)
  score <- unname(signature_score(d$counts, d$up, d$down) - control)
  cells <- wb_cells(dir, colnames(d$counts))
  parts <- list(specificity = sp,
                depth = wb_balance(unname(colSums(raw)), d$case, score, X))
  if (!is.null(cells)) parts$cells <- wb_balance(cells, d$case, score, X)
  # In pairs the comparison with random sets stays unreliable when uneven.
  if (is.null(X) && any(vapply(parts[-1], wb_uneven, NA)))
    parts$specificity <- wb_no_specificity()
  fmt <- function(v) if (is.character(v)) v else if (is.na(v)) "NA" else sprintf("%.17g", v)
  unlist(lapply(names(parts), function(p)
    paste0(p, ".", names(parts[[p]]), "\t", vapply(parts[[p]], fmt, ""))))
}

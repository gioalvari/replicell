# Prospective validation of the workbench design-only power planning.
#
# Compares the analytic fixed-design noncentral-t power (docs/
# robustness-contract.md, "planning") with Monte Carlo rejection rates of the
# conventional two-sided OLS t test, and reports HC3/t rejection rates for the
# same simulated data, under (A) homoskedastic Gaussian errors and (B) a
# specified heteroskedastic stress scenario. Uses only the design (group and
# numeric covariates) of a donors.tsv; no expression or score data.
#
# Usage: Rscript --vanilla stats/validate_workbench_power.R [DONORS_TSV] [REPS]
# Default DONORS_TSV: workbench/public/demo/donors.tsv (repo root); REPS 20000.
# Output: aggregate table on stdout only.

.SEED <- 20261222L
.ALPHA <- 0.05
.EFFECTS <- c(0, 0.2, 0.5, 0.8) # in residual SD units
.HET_RATIO <- 3 # stress: control-group error variance / case-group variance

script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) dirname(normalizePath(f)) else getwd()
}

read_design <- function(path) {
  d <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(identical(names(d)[1:2], c("donor", "group")),
            all(d$group %in% c("case", "control")), !anyNA(d))
  covs <- as.matrix(d[, -(1:2), drop = FALSE])
  stopifnot(is.numeric(covs), all(is.finite(covs)))
  X <- cbind(intercept = 1, case = as.numeric(d$group == "case"), covs)
  stopifnot(qr(X)$rank == ncol(X), nrow(X) - ncol(X) >= 3)
  X
}

# Analytic planning exactly as in the contract.
planning <- function(X, alpha = .ALPHA) {
  XtXi <- solve(crossprod(X))
  s <- sqrt(XtXi[2, 2])
  df <- nrow(X) - ncol(X)
  tc <- stats::qt(1 - alpha / 2, df)
  pow <- function(d) {
    ncp <- d / s
    1 - stats::pt(tc, df, ncp) + stats::pt(-tc, df, ncp)
  }
  mde <- stats::uniroot(function(d) pow(d) - 0.8, c(1e-6, 100), tol = 1e-10)$root
  list(s = s, df = df, tc = tc, power = pow, mde80 = mde)
}

# Vectorised OLS over replicate columns: conventional and HC3 t statistics.
t_stats <- function(X, Y) {
  XtXi <- solve(crossprod(X))
  A <- XtXi %*% t(X) # p x n
  a <- A[2, ]
  h <- rowSums((X %*% XtXi) * X)
  B2 <- drop(a %*% Y)
  E <- Y - X %*% (A %*% Y)
  df <- nrow(X) - ncol(X)
  se_ols <- sqrt(colSums(E^2) / df * XtXi[2, 2])
  se_hc3 <- sqrt(colSums((a^2 / (1 - h)^2) * E^2))
  list(ols = B2 / se_ols, hc3 = B2 / se_hc3, est = B2)
}

# Sanity check of the vectorised algebra against lm + sandwich::vcovHC.
check_algebra <- function(X) {
  set.seed(1L)
  Y <- matrix(stats::rnorm(nrow(X) * 3), nrow(X))
  ts <- t_stats(X, Y)
  for (j in 1:3) {
    fit <- stats::lm(Y[, j] ~ 0 + X)
    se <- sqrt(diag(sandwich::vcovHC(fit, type = "HC3")))[2]
    se0 <- summary(fit)$coefficients[2, 2]
    stopifnot(abs(stats::coef(fit)[2] / se - ts$hc3[j]) < 1e-8,
              abs(stats::coef(fit)[2] / se0 - ts$ols[j]) < 1e-8)
  }
  invisible(TRUE)
}

simulate <- function(X, d, sd_i, reps, tc) {
  n <- nrow(X)
  mu <- d * X[, 2]
  Y <- mu + sd_i * matrix(stats::rnorm(n * reps), n, reps)
  ts <- t_stats(X, Y)
  c(ols = mean(abs(ts$ols) > tc), hc3 = mean(abs(ts$hc3) > tc))
}

main <- function(args) {
  path <- if (length(args) >= 1L) args[1] else
    file.path(script_dir(), "..", "workbench", "public", "demo", "donors.tsv")
  reps <- if (length(args) >= 2L) as.integer(args[2]) else 20000L
  stopifnot(reps >= 10000L)
  X <- read_design(path)
  check_algebra(X)
  pl <- planning(X)
  case <- X[, 2] == 1
  # Stress: variance ratio control:case = .HET_RATIO, scaled so the
  # donor-average error variance equals 1 (effect still in units of that SD).
  v <- ifelse(case, 1, .HET_RATIO)
  sd_het <- sqrt(v / mean(v))
  sd_hom <- rep(1, nrow(X))
  effects <- c(.EFFECTS, pl$mde80)
  set.seed(.SEED)
  rows <- lapply(seq_along(effects), function(k) {
    d <- effects[k]
    a <- if (d == 0) .ALPHA else pl$power(d)
    hom <- simulate(X, d, sd_hom, reps, pl$tc)
    het <- simulate(X, d, sd_het, reps, pl$tc)
    data.frame(effect = if (k == length(effects)) sprintf("MDE80=%.3f", d)
                        else sprintf("%.1f", d),
               analytic = a, hom_ols = hom[["ols"]], hom_hc3 = hom[["hc3"]],
               het_ols = het[["ols"]], het_hc3 = het[["hc3"]],
               z_hom_ols = (hom[["ols"]] - a) / sqrt(a * (1 - a) / reps))
  })
  res <- do.call(rbind, rows)
  cat(sprintf("design: n=%d (case %d, control %d), p=%d, df=%d, s=%.4f\n",
              nrow(X), sum(case), sum(!case), ncol(X), pl$df, pl$s))
  cat(sprintf("reps=%d per cell, seed=%d, alpha=%.2f, max MC SE=%.4f\n",
              reps, .SEED, .ALPHA, 0.5 / sqrt(reps)))
  cat(sprintf("stress: error SD case=%.3f control=%.3f (variance ratio %g)\n",
              sd_het[case][1], sd_het[!case][1], .HET_RATIO))
  out <- res
  num <- vapply(out, is.numeric, TRUE)
  out[num] <- lapply(out[num], function(x) sprintf("%.4f", x))
  out$z_hom_ols <- sprintf("%.2f", res$z_hom_ols)
  utils::write.table(out, stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("R %s; sandwich %s\n", getRversion(),
              as.character(utils::packageVersion("sandwich"))))
  invisible(res)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))

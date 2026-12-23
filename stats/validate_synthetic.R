# Synthetic-only validation of the primary model (STUDY_PROTOCOL.md sections 5-7).
#
# Usage (from repository root):
#   Rscript --vanilla stats/validate_synthetic.R [n_sim] [seed]
# Defaults: n_sim = 2000, seed = 20261221; n_sim >= 100 (100 = smoke run).
#
# Uses no real data, reads no input files, and prints only an aggregate TSV
# (section, scenario, metric, value) on stdout. Warnings are promoted to
# errors and counted as failures; failures are never dropped. Exit status is
# non-zero when any failure or contract violation occurs.
#
# Part 1 (Monte Carlo) exercises fit_signature() on a fixed, full-rank,
# unconfounded synthetic design of 17 ND + 17 T2D donors with scores drawn
# directly from the regression model. It does NOT involve TMM/log-CPM.
# Rejection under the nulls estimates the nominal false-positive rate; the
# Wilson interval describes Monte Carlo precision only. Rates under the
# alternatives are simulation summaries for this fixed design, not power
# promises for the study data.
# Part 2 is a deterministic end-to-end smoke test: synthetic counts ->
# signature_score() -> fit_signature(), with an artificial direction.

ALPHA <- 0.05
DEFAULT_N_SIM <- 2000L
DEFAULT_SEED <- 20261221L
MIN_N_SIM <- 100L
N_PER_GROUP <- 17L
EFFECT_SD <- 1.07 # protocol section 7 MDE, in residual SD units
N_UP <- 58L
N_DOWN <- 20L
N_OTHER <- 422L
RESULT_NAMES <- c("estimate", "se", "df", "p_value", "ci_low", "ci_high",
                  "conclusion")
MAX_SEED <- .Machine$integer.max - 103L # largest offset added is 103
MODEL_DF <- 29 # 34 donors - 5 coefficients (protocol section 7)
P_TOL <- 1e-8 # tolerance for the p vs CI coherence check at the boundary
CONCLUSIONS <- c("supported", "opposite", "inconclusive")

parse_args <- function(args) {
  if (length(args) > 2L) stop("usage: validate_synthetic.R [n_sim] [seed]")
  as_int <- function(x, what) {
    if (!grepl("^[0-9]+$", x)) stop(what, " must be a nonnegative integer")
    v <- suppressWarnings(as.integer(x))
    if (is.na(v)) stop(what, " out of range")
    v
  }
  n_sim <- if (length(args) >= 1L) as_int(args[[1L]], "n_sim") else DEFAULT_N_SIM
  seed <- if (length(args) >= 2L) as_int(args[[2L]], "seed") else DEFAULT_SEED
  if (n_sim < MIN_N_SIM) stop("n_sim must be >= ", MIN_N_SIM)
  if (seed > MAX_SEED) stop("seed must be <= ", MAX_SEED, " (offsets are added)")
  list(n_sim = n_sim, seed = seed)
}

#' Fixed synthetic donor design: balanced, unconfounded, full rank.
synthetic_donors <- function() {
  n <- 2L * N_PER_GROUP
  i <- seq_len(N_PER_GROUP)
  donors <- data.frame(
    pseudonym = sprintf("SYN%02d", seq_len(n)),
    diagnosis = rep(c("ND", "T2D"), each = N_PER_GROUP),
    age = rep(30 + (i * 7) %% 41, 2L), # same age profile in both groups
    sex = rep(ifelse(i %% 2L == 0L, "female", "male"), 2L),
    chemistry = rep(ifelse(i %% 3L == 0L, "v2", "v3"), 2L),
    stringsAsFactors = FALSE
  )
  x <- stats::model.matrix(~ diagnosis + age + sex + chemistry, donors)
  if (qr(x)$rank != ncol(x)) stop("synthetic design is not full rank")
  donors
}

#' Check the fit_signature() return contract; returns NULL or a message.
contract_problem <- function(res) {
  if (!is.list(res) || !identical(sort(names(res)), sort(RESULT_NAMES))) {
    return("bad result names")
  }
  num <- unlist(res[setdiff(RESULT_NAMES, "conclusion")])
  if (!is.numeric(num) || length(num) != 6L || any(!is.finite(num))) {
    return("non-finite or non-scalar numeric fields")
  }
  if (res$se <= 0 || res$p_value < 0 || res$p_value > 1 ||
      res$ci_low > res$estimate || res$ci_high < res$estimate) {
    return("inconsistent numeric fields")
  }
  if (abs(res$df - MODEL_DF) > 1e-12) return("df is not 29")
  excludes0 <- res$ci_low > 0 || res$ci_high < 0
  at_boundary <- abs(res$p_value - ALPHA) <= P_TOL ||
    min(abs(c(res$ci_low, res$ci_high))) <= P_TOL
  if (!at_boundary && excludes0 != (res$p_value < ALPHA)) {
    return("CI and two-sided p disagree")
  }
  expected <- if (res$ci_low > 0) "supported" else if (res$ci_high < 0)
    "opposite" else "inconclusive"
  if (!identical(res$conclusion, expected)) return("conclusion/CI mismatch")
  NULL
}

safe_fit <- function(scores, donors, fit = fit_signature) {
  out <- tryCatch(
    withCallingHandlers(fit(scores, donors),
                        warning = function(w) stop("warning: ",
                                                   conditionMessage(w))),
    error = function(e) structure(list(), failure = "error")
  )
  if (!is.null(attr(out, "failure"))) return(list(ok = FALSE, kind = "error"))
  prob <- contract_problem(out)
  if (!is.null(prob)) return(list(ok = FALSE, kind = "contract"))
  list(ok = TRUE, res = out)
}

wilson <- function(k, n, z = stats::qnorm(0.975)) {
  if (n == 0L) return(c(NA_real_, NA_real_))
  p <- k / n
  d <- 1 + z^2 / n
  c0 <- (p + z^2 / (2 * n)) / d
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(c0 - h, c0 + h)
}

mc_scenarios <- function() {
  list(
    null_homoscedastic = list(effect = 0, hetero = FALSE, expect = NA),
    null_heteroscedastic = list(effect = 0, hetero = TRUE, expect = NA),
    positive_mde = list(effect = EFFECT_SD, hetero = FALSE,
                        expect = "supported"),
    negative_mde = list(effect = -EFFECT_SD, hetero = FALSE,
                        expect = "opposite")
  )
}

#' Simulate one scenario; returns a named numeric vector of aggregates.
#' Rates and coverage use n_sim as denominator: a failed replicate counts as
#' a non-rejection, no expected direction and no coverage. Bias (bias_valid)
#' is averaged over valid replicates only. `fit` is injectable for tests.
simulate_scenario <- function(sc, donors, n_sim, fit = fit_signature) {
  t2d <- as.numeric(donors$diagnosis == "T2D")
  age_c <- donors$age - mean(donors$age)
  # Residual SD 1 on average; heteroscedastic: larger in T2D and in v2.
  sd_i <- if (sc$hetero) {
    s <- ifelse(t2d == 1, 1.6, 0.6) * ifelse(donors$chemistry == "v2", 1.4, 0.8)
    s / sqrt(mean(s^2))
  } else rep(1, nrow(donors))
  mu <- 0.3 + sc$effect * t2d + 0.02 * age_c +
    0.2 * (donors$sex == "male") - 0.3 * (donors$chemistry == "v2")
  rej <- sup <- cover <- 0L
  err <- con <- n_ok <- 0L
  est_sum <- 0
  for (r in seq_len(n_sim)) {
    y <- stats::setNames(mu + stats::rnorm(nrow(donors), sd = sd_i),
                         donors$pseudonym)
    f <- safe_fit(y, donors, fit)
    if (!f$ok) {
      if (f$kind == "error") err <- err + 1L else con <- con + 1L
      next
    }
    res <- f$res
    rej <- rej + (res$p_value < ALPHA)
    if (!is.na(sc$expect)) sup <- sup + identical(res$conclusion, sc$expect)
    cover <- cover + (res$ci_low <= sc$effect && sc$effect <= res$ci_high)
    est_sum <- est_sum + res$estimate
    n_ok <- n_ok + 1L
  }
  wb <- wilson(rej, n_sim)
  c(n_sim = n_sim, n_ok = n_ok, n_error = err, n_contract_violation = con,
    reject_rate = rej / n_sim,
    reject_wilson_low = wb[1L], reject_wilson_high = wb[2L],
    expected_direction_rate = if (is.na(sc$expect)) NA_real_ else sup / n_sim,
    ci_coverage = cover / n_sim,
    bias_valid = if (n_ok) est_sum / n_ok - sc$effect else NA_real_,
    true_effect = sc$effect)
}

run_monte_carlo <- function(n_sim, seed) {
  donors <- synthetic_donors()
  scs <- mc_scenarios()
  rows <- list()
  for (k in seq_along(scs)) {
    set.seed(seed + k - 1L, kind = "Mersenne-Twister", normal.kind =
               "Inversion", sample.kind = "Rejection")
    agg <- simulate_scenario(scs[[k]], donors, n_sim)
    rows[[k]] <- data.frame(section = "monte_carlo", scenario = names(scs)[k],
                            metric = names(agg), value = unname(agg),
                            stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

#' Synthetic count matrix with a known log2 shift for T2D donors.
synthetic_counts <- function(donors, log2_shift, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  genes <- c(sprintf("UP%03d", seq_len(N_UP)), sprintf("DN%03d", seq_len(N_DOWN)),
             sprintf("OT%03d", seq_len(N_OTHER)))
  base <- stats::rgamma(length(genes), shape = 1.5, rate = 1 / 40)
  lib <- round(stats::runif(nrow(donors), 0.6, 1.6) * 1e5) / 1e5
  t2d <- donors$diagnosis == "T2D"
  fc <- matrix(1, length(genes), nrow(donors))
  fc[seq_len(N_UP), t2d] <- 2^log2_shift
  fc[N_UP + seq_len(N_DOWN), t2d] <- 2^(-log2_shift)
  mu <- outer(base, lib) * fc
  counts <- matrix(stats::rnbinom(length(mu), mu = mu, size = 20),
                   nrow = length(genes),
                   dimnames = list(genes, donors$pseudonym))
  storage.mode(counts) <- "double"
  counts
}

run_smoke <- function(seed) {
  donors <- synthetic_donors()
  up <- sprintf("UP%03d", seq_len(N_UP))
  down <- sprintf("DN%03d", seq_len(N_DOWN))
  cases <- list(null = 0, positive = 1, negative = -1)
  rows <- list()
  for (k in seq_along(cases)) {
    counts <- synthetic_counts(donors, cases[[k]], seed + 100L + k)
    s <- signature_score(counts, up, down)
    aligned <- identical(names(s), donors$pseudonym)
    f <- safe_fit(s, donors)
    perm <- rev(seq_along(s))
    f2 <- safe_fit(s[perm], donors) # order must not matter (name alignment)
    order_invariant <- f$ok && f2$ok &&
      isTRUE(all.equal(f$res$estimate, f2$res$estimate))
    concl <- if (f$ok) match(f$res$conclusion, CONCLUSIONS) else NA_real_
    expected <- c(null = NA, positive = 1, negative = 2)[[names(cases)[k]]]
    vals <- c(true_log2_shift = cases[[k]], scores_named_aligned = aligned,
              fit_ok = f$ok, order_invariant = order_invariant,
              estimate = if (f$ok) f$res$estimate else NA_real_,
              p_value = if (f$ok) f$res$p_value else NA_real_,
              conclusion_code = concl,
              expected_conclusion_met = if (is.na(expected)) NA_real_ else
                isTRUE(concl == expected))
    rows[[k]] <- data.frame(section = "smoke_counts", scenario = names(cases)[k],
                            metric = names(vals), value = unname(vals),
                            stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

#' Number of problems in an aggregate table (failures, smoke mismatches).
count_problems <- function(tab) {
  g <- function(sec, met) tab$value[tab$section == sec & tab$metric == met]
  sum(g("monte_carlo", "n_error"), g("monte_carlo", "n_contract_violation")) +
    sum(g("smoke_counts", "scores_named_aligned") != 1) +
    sum(g("smoke_counts", "fit_ok") != 1) +
    sum(g("smoke_counts", "order_invariant") != 1) +
    sum(na.omit(g("smoke_counts", "expected_conclusion_met")) != 1)
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  options(warn = 2L)
  p <- parse_args(args)
  source("stats/R/score.R")
  source("stats/R/model.R")
  tab <- rbind(
    data.frame(section = "run", scenario = "all",
               metric = c("n_sim", "seed", "alpha", "n_donors"),
               value = c(p$n_sim, p$seed, ALPHA, 2L * N_PER_GROUP)),
    run_monte_carlo(p$n_sim, p$seed),
    run_smoke(p$seed)
  )
  n_prob <- count_problems(tab)
  tab <- rbind(tab, data.frame(section = "run", scenario = "all",
                               metric = "n_problems", value = n_prob))
  tab$value <- formatC(tab$value, digits = 6L, format = "g")
  utils::write.table(tab, stdout(), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  if (n_prob > 0) quit(status = 1L, save = "no")
  invisible(tab)
}

if (sys.nframe() == 0L) main()

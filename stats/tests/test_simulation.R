# Unit tests for stats/validate_synthetic.R (base R only, no full simulation).
# Run from repository root: Rscript --vanilla stats/tests/test_simulation.R

options(warn = 2L)
source("stats/validate_synthetic.R") # main() does not run when sourced
source("stats/R/score.R")
source("stats/R/model.R")

check <- function(cond, msg) if (!isTRUE(cond)) stop("FAIL: ", msg, call. = FALSE)
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# Argument parsing
check(identical(parse_args(character()),
                list(n_sim = 2000L, seed = 20261221L)), "defaults")
check(identical(parse_args(c("100", "7")), list(n_sim = 100L, seed = 7L)),
      "explicit args")
check(fails(parse_args("99")), "n_sim minimum")
check(fails(parse_args("1e3")), "non-integer rejected")
check(fails(parse_args(c("100", "1", "x"))), "too many args")
check(fails(parse_args(c("100", as.character(MAX_SEED + 1L)))), "seed max")
check(parse_args(c("100", as.character(MAX_SEED)))$seed == MAX_SEED, "seed ok")

# Design: 17/17, unconfounded with covariates, full rank
d <- synthetic_donors()
check(nrow(d) == 34L && all(table(d$diagnosis) == 17L), "group sizes")
check(!anyDuplicated(d$pseudonym), "unique pseudonyms")
for (v in c("age", "sex", "chemistry")) {
  check(identical(d[[v]][d$diagnosis == "ND"], d[[v]][d$diagnosis == "T2D"]),
        paste("balanced", v))
}
check(setequal(d$sex, c("female", "male")) && setequal(d$chemistry, c("v2", "v3")),
      "covariate levels")

# Wilson interval
w <- wilson(5L, 100L)
check(w[1] < 0.05 && w[2] > 0.05 && w[1] > 0 && w[2] < 1, "wilson brackets p")
check(all(wilson(0L, 50L) >= 0), "wilson at zero")

# Contract checker
good <- list(estimate = 1, se = 0.4, df = 29, p_value = 0.02, ci_low = 0.2,
             ci_high = 1.8, conclusion = "supported")
check(is.null(contract_problem(good)), "valid contract")
check(!is.null(contract_problem(modifyList(good, list(conclusion =
  "inconclusive")))), "conclusion mismatch detected")
check(!is.null(contract_problem(good[-1])), "missing field detected")
check(!is.null(contract_problem(modifyList(good, list(df = 30)))), "df != 29")
check(!is.null(contract_problem(modifyList(good, list(p_value = 0.2)))),
      "CI excludes 0 but p >= alpha detected")
incl <- list(estimate = 0.5, se = 0.4, df = 29, p_value = 0.01, ci_low = -0.3,
             ci_high = 1.3, conclusion = "inconclusive")
check(!is.null(contract_problem(incl)), "CI includes 0 but p < alpha detected")
check(is.null(contract_problem(modifyList(good, list(p_value = ALPHA)))),
      "boundary p tolerated")

# Failure accounting via injected stub: fail every other replicate
k <- 0L
stub <- function(scores, donors) {
  k <<- k + 1L
  if (k %% 2L == 0L) stop("injected")
  list(estimate = 2, se = 0.1, df = 29, p_value = 1e-6, ci_low = 1.8,
       ci_high = 2.2, conclusion = "supported")
}
z <- simulate_scenario(list(effect = 2, hetero = FALSE, expect = "supported"),
                       synthetic_donors(), 10L, fit = stub)
check(z[["n_ok"]] == 5 && z[["n_error"]] == 5, "failures counted")
check(z[["reject_rate"]] == 0.5 && z[["expected_direction_rate"]] == 0.5 &&
        z[["ci_coverage"]] == 0.5, "n_sim denominators")
check(z[["bias_valid"]] == 0, "bias over valid only")
check(all(abs(wilson(5L, 10L) - z[c("reject_wilson_low",
  "reject_wilson_high")]) < 1e-12), "wilson uses n_sim")
bad <- function(scores, donors) list(estimate = 1)
zb <- simulate_scenario(list(effect = 0, hetero = TRUE, expect = NA),
                        synthetic_donors(), 3L, fit = bad)
check(zb[["n_contract_violation"]] == 3 && zb[["reject_rate"]] == 0 &&
        is.na(zb[["bias_valid"]]), "contract violations counted")
w <- function(scores, donors) { warning("w"); stub(scores, donors) }
zw <- simulate_scenario(list(effect = 0, hetero = FALSE, expect = NA),
                        synthetic_donors(), 2L, fit = w)
check(zw[["n_error"]] == 2, "warnings counted as failures")

# Reproducibility of a tiny Monte Carlo (bypasses the n_sim minimum)
sc <- mc_scenarios()$positive_mde
set.seed(11); a <- simulate_scenario(sc, d, 5L)
set.seed(11); b <- simulate_scenario(sc, d, 5L)
check(identical(a, b), "MC reproducible with seed")
check(a[["n_ok"]] + a[["n_error"]] + a[["n_contract_violation"]] == 5,
      "failures accounted for")

# Summary/problem counting
tab <- data.frame(section = c("monte_carlo", "monte_carlo", "smoke_counts"),
                  scenario = "x",
                  metric = c("n_error", "n_contract_violation", "fit_ok"),
                  value = c(1, 0, 0))
check(count_problems(tab) == 2, "count_problems")

# Synthetic counts are integer-valued with synthetic names; deterministic
c1 <- synthetic_counts(d, 1, 3L); c2 <- synthetic_counts(d, 1, 3L)
check(identical(c1, c2), "counts reproducible")
check(all(c1 == round(c1)) && all(c1 >= 0), "counts integer-valued")
check(identical(colnames(c1), d$pseudonym), "count columns are pseudonyms")

cat("test_simulation.R: all checks passed\n")

# Unit tests for stats/R/model.R (synthetic data only).
# Run from repo root: Rscript --vanilla stats/tests/test_model.R

source("stats/R/model.R")

n_fail <- 0L
check <- function(name, cond) {
  if (isTRUE(cond)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}
expect_error <- function(name, expr, pattern) {
  msg <- tryCatch({ force(expr); NA_character_ }, error = function(e) conditionMessage(e))
  check(name, !is.na(msg) && grepl(pattern, msg))
}

make_donors <- function() {
  set.seed(11)
  data.frame(
    pseudonym = sprintf("D%02d", 1:34),
    diagnosis = rep(c("T2D", "ND"), each = 17),
    age = round(runif(34, 30, 70)),
    sex = rep(c("female", "male"), 17),
    chemistry = rep(c("v2", "v2", "v3"), length.out = 34),
    bmi = runif(34, 20, 35),
    stringsAsFactors = FALSE
  )
}
make_scores <- function(d, effect, sd = 0.1, seed = 7) {
  set.seed(seed)
  s <- 1 + effect * (d$diagnosis == "T2D") + 0.01 * (d$age - 50) +
    0.2 * (d$sex == "male") - 0.3 * (d$chemistry == "v3") + rnorm(nrow(d), 0, sd)
  stats::setNames(s, d$pseudonym)
}

# Independent oracle: normal equations + HC3 sandwich by hand.
oracle <- function(scores, d) {
  y <- unname(scores[d$pseudonym])
  a <- d$age - mean(d$age)
  X <- cbind(1, d$diagnosis == "T2D", a, d$sex == "male", d$chemistry == "v3") * 1
  A <- solve(t(X) %*% X)
  b <- A %*% t(X) %*% y
  e <- as.vector(y - X %*% b)
  h <- diag(X %*% A %*% t(X))
  meat <- t(X) %*% diag(e^2 / (1 - h)^2) %*% X
  V <- A %*% meat %*% A
  se <- sqrt(V[2, 2])
  list(estimate = b[2], se = se,
       ci_low = b[2] - qt(0.975, 29) * se, ci_high = b[2] + qt(0.975, 29) * se,
       p_value = 2 * pt(-abs(b[2] / se), 29))
}

d <- make_donors()
s <- make_scores(d, 1)
r <- fit_signature(s, d)
o <- oracle(s, d)
check("fields", identical(names(r), c("estimate", "se", "df", "p_value",
                                      "ci_low", "ci_high", "conclusion")))
check("scalars", all(vapply(r, length, 1L) == 1L))
check("df 29", r$df == 29)
for (k in c("estimate", "se", "ci_low", "ci_high", "p_value")) {
  check(paste("oracle", k), abs(r[[k]] - o[[k]]) < 1e-8)
}
check("known effect recovered", abs(r$estimate - 1) < 0.2)
check("supported", r$conclusion == "supported")
check("sandwich available", requireNamespace("sandwich", quietly = TRUE))

r_neg <- fit_signature(make_scores(d, -1), d)
check("opposite", r_neg$conclusion == "opposite" && r_neg$estimate < 0)

r_null <- fit_signature(make_scores(d, 0, sd = 1, seed = 3), d)
check("near-null inconclusive", r_null$conclusion == "inconclusive" &&
        r_null$ci_low < 0 && r_null$ci_high > 0)

# Reordering of scores and donor rows must not change the result.
perm <- sample(34)
r_perm <- fit_signature(s[rev(names(s))], d[perm, ])
check("reorder invariant", abs(r_perm$estimate - r$estimate) < 1e-10 &&
        abs(r_perm$se - r$se) < 1e-10)

# Extra columns ignored.
d_nobmi <- d; d_nobmi$bmi <- NULL
check("extra columns ignored", abs(fit_signature(s, d_nobmi)$estimate - r$estimate) < 1e-12)

# Rejections.
s_na <- s; s_na[1] <- NA
expect_error("NA score", fit_signature(s_na, d), "non-finite")
expect_error("unnamed scores", fit_signature(unname(s), d), "named")
s_dup <- s; names(s_dup)[2] <- names(s_dup)[1]
expect_error("duplicate score names", fit_signature(s_dup, d), "duplicate")
d_dup <- d; d_dup$pseudonym[2] <- d_dup$pseudonym[1]
expect_error("duplicate pseudonyms", fit_signature(s, d_dup), "duplicate")
expect_error("missing donor score", fit_signature(s[-1], d), "do not match")
s_extra <- c(s, D99 = 1)
expect_error("extra score", fit_signature(s_extra, d), "do not match")
s_mis <- s; names(s_mis)[1] <- "X01"
expect_error("ID mismatch", fit_signature(s_mis, d), "do not match")
d_nocol <- d; d_nocol$sex <- NULL
expect_error("missing column", fit_signature(s, d_nocol), "missing columns")
d_naage <- d; d_naage$age[3] <- NA
expect_error("missing age", fit_signature(s, d_naage), "age")
d_nasex <- d; d_nasex$sex[3] <- NA
expect_error("missing sex", fit_signature(s, d_nasex), "missing values")
d_sex <- d; d_sex$sex[3] <- "M"
expect_error("unknown sex", fit_signature(s, d_sex), "unknown values")
d_chem <- d; d_chem$chemistry[3] <- "v4"
expect_error("unknown chemistry", fit_signature(s, d_chem), "unknown values")
d_pd <- d; d_pd$diagnosis[1] <- "PD"
expect_error("PD rejected", fit_signature(s, d_pd), "PD")
d_oth <- d; d_oth$diagnosis[1] <- "T1D"
expect_error("other diagnosis", fit_signature(s, d_oth), "unknown values")
d_n <- d; d_n$diagnosis[1] <- "ND"
expect_error("not 17+17", fit_signature(s, d_n), "17")
d_sing <- d; d_sing$chemistry <- "v2"
expect_error("singular design", fit_signature(s, d_sing), "full rank")
d_col <- d; d_col$sex <- ifelse(d$chemistry == "v3", "male", "female")
expect_error("collinear sex/chem", fit_signature(s, d_col), "full rank")
expect_error("injection text not evaluated",
             { d_inj <- d; d_inj$sex[1] <- "male + system('true')"; fit_signature(s, d_inj) },
             "unknown values")
# Leverage 1: only donor with chemistry v3.
d_lev <- d; d_lev$chemistry <- "v2"; d_lev$chemistry[5] <- "v3"
expect_error("leverage 1", fit_signature(s, d_lev), "leverage")

# Degenerate residual variance.
s_const <- stats::setNames(rep(3, 34), d$pseudonym)
expect_error("constant response", fit_signature(s_const, d), "residual variance")
s_trt <- stats::setNames(as.numeric(d$diagnosis == "T2D"), d$pseudonym)
expect_error("exact treatment-only response", fit_signature(s_trt, d), "residual variance")

# Shape guards.
d_mat <- d; d_mat$age <- cbind(d$age, d$age)
expect_error("matrix age column", fit_signature(s, d_mat), "plain vector")
d_lst <- d; d_lst$sex <- I(as.list(d$sex))
expect_error("list sex column", fit_signature(s, d_lst), "plain vector")

if (n_fail > 0L) {
  cat(n_fail, "test(s) failed\n"); quit(status = 1L, save = "no")
}
cat("All model tests passed\n")

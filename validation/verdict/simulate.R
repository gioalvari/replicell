# Old and new verdict on the same repeats (see PROTOCOL.md).
# Run from the repository root:
#   Rscript --vanilla validation/verdict/simulate.R DATA_DIR OUT_TSV [REPS] [CORES]
# The second tissue sets SIGNATURE and SEED (see validation/blood/README.md).
# "new" calls the shipped functions; "old" is version 0.8 (raw score, HC3, residual df).
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")
args <- commandArgs(TRUE)
dir <- args[1]; out <- args[2]
reps <- if (length(args) > 2L) as.integer(args[3]) else 2000L
cores <- if (length(args) > 3L) as.integer(args[4]) else max(1L, parallel::detectCores() - 2L)
SEED <- if (nzchar(Sys.getenv("PILOT"))) 1L else as.integer(Sys.getenv("SEED", "20261231"))
MAX_LEVERAGE <- 0.99 # as in src/replicell/workbench/inputs.py
EXTRA_SD <- 0.6

read_counts <- function(f) as.matrix(read.delim(file.path(dir, f), row.names = 1, check.names = FALSE))
donors <- read.delim(file.path(dir, "donors.tsv"))
sizes <- c("50", "200", "400")
counts <- c(list(all = read_counts("counts.tsv")),
            setNames(lapply(sizes, function(s) read_counts(paste0("cells", s, ".tsv"))), sizes))
sig <- read.delim(Sys.getenv("SIGNATURE", "examples/heart-dcm/signature.tsv"))
sig <- sig[sig$gene %in% rownames(counts$all), ]
UP <- sig$gene[sig$direction == "up"]; DOWN <- sig$gene[sig$direction == "down"]

scenario <- function(name, n1 = 10, n0 = n1, effect = 0, covariates = FALSE, small = FALSE,
                     cells1 = "all", cells0 = "all", half = FALSE, varied = FALSE)
  list(name = name, n1 = n1, n0 = n0, effect = effect, covariates = covariates, small = small,
       cells1 = cells1, cells0 = cells0, half = half, varied = varied)
S <- c(
  lapply(c(4, 6, 10, 20), function(n) scenario(paste0("null-", n), n)),
  lapply(c(4, 6, 10), function(n) scenario(paste0("null-", n, "-adjusted"), n, covariates = TRUE)),
  list(scenario("null-6-vs-20", 6, 20),
       scenario("null-6-vs-20-adjusted", 6, 20, covariates = TRUE),
       scenario("null-6-vs-20-varied", 6, 20, varied = TRUE),
       scenario("null-50-200", cells1 = "50", cells0 = "200"),
       scenario("null-50-400", cells1 = "50", cells0 = "400"),
       scenario("null-200-400", cells1 = "200", cells0 = "400"),
       scenario("null-50-200-adjusted", cells1 = "50", cells0 = "200", covariates = TRUE),
       scenario("null-half-reads", half = TRUE),
       scenario("null-50-200-small-signature", cells1 = "50", cells0 = "200", small = TRUE),
       scenario("null-small-signature", small = TRUE)),
  unlist(lapply(c(0.5, 1), function(e) lapply(c(4, 6, 10, 20), function(n)
    scenario(paste0("effect-", e, "-", n), n, effect = e))), recursive = FALSE),
  list(scenario("effect-1-6-adjusted", 6, effect = 1, covariates = TRUE),
       scenario("effect-1-50-200", effect = 1, cells1 = "50", cells0 = "200"),
       scenario("effect-minus-1-50-200", effect = -1, cells1 = "50", cells0 = "200")))

thin <- function(x, p) { x[] <- rbinom(length(x), as.vector(x), p); x }

fit_many_hc3 <- function(Y, X) {
  Q <- qr.Q(qr(X))
  a <- drop(X %*% solve(crossprod(X)))[, "case"]
  E <- Y - Q %*% crossprod(Q, Y)
  list(estimate = drop(crossprod(Y, a)),
       se = sqrt(drop(crossprod(E^2, (a / (1 - rowSums(Q^2)))^2))))
}

one <- function(s, i, r) {
  set.seed(SEED + 100000L * i + r)
  row <- data.frame(scenario = s$name, rep = r, status = "refused")
  for (v in c("old", "new"))
    row[paste0(v, c("_estimate", "_low", "_high", "_random_high", "_random_low"))] <- NA_real_
  pool <- which(donors$case == 1)
  if (s$cells1 != "all")
    pool <- pool[paste0(donors$donor[pool], ".1") %in% colnames(counts[["50"]])]
  n <- s$n1 + s$n0
  case <- rep(c(1, 0), c(s$n1, s$n0))
  if (s$varied && runif(1) < 0.5) case <- 1 - case
  who <- sample(pool, n)
  X <- cbind("(Intercept)" = 1, case = case)
  if (s$covariates) X <- cbind(X, cov1 = donors$age[who], cov2 = donors$male[who])
  q <- qr(X)
  if (q$rank < ncol(X) || max(rowSums(qr.Q(q)^2)) >= MAX_LEVERAGE) return(row)
  if (s$cells1 == "all") m <- counts$all[, who] else {
    id <- paste0(donors$donor[who], ".", sample.int(10L, n, replace = TRUE))
    m <- cbind(counts[[s$cells1]][, id[case == 1]], counts[[s$cells0]][, id[case == 0]])
  }
  up <- UP; down <- DOWN
  if (s$small) { up <- sample(UP, 40); down <- sample(DOWN, 20) }
  if (s$half) m[, case == 1] <- thin(m[, case == 1], 0.5)
  if (s$varied) for (j in seq_len(s$n1)) { # the first n1 columns are the smaller group
    z <- rnorm(1, 0, EXTRA_SD)
    g <- if (z > 0) down else up
    m[g, j] <- thin(m[g, j], 2^-abs(z))
  }
  if (s$effect != 0) { # binomial thinning: true log2 changes of +-effect/2
    p <- 2^(-abs(s$effect) / 2)
    high <- case == as.numeric(s$effect > 0)
    m[up, !high] <- thin(m[up, !high], p)
    m[down, high] <- thin(m[down, high], p)
  }
  lc <- signature_logcpm(m)
  iu <- match(up, rownames(lc)); id <- match(down, rownames(lc))
  score <- function(u, v) colMeans(lc[u, , drop = FALSE]) - colMeans(lc[v, , drop = FALSE])
  sets <- wb_null_sets(rowMeans(lc), iu, id, WB_NULL_SETS)
  if (is.null(sets)) stop("no sets")
  random <- vapply(seq_len(WB_NULL_SETS), function(k) score(sets$up[, k], sets$down[, k]), numeric(n))
  # As wb_specificity, in both directions and with new sets in every repeat.
  check <- function(f, own) {
    centre <- mean(f$estimate)
    t0 <- (own$estimate - centre) / own$se
    tc <- (f$estimate - centre) / f$se
    c(1 + sum(tc >= t0), 1 + sum(tc <= t0)) / (1 + WB_NULL_SETS)
  }
  row$status <- "ok"
  own <- lapply(fit_many_hc3(cbind(score(iu, id)), X), unname)
  half <- stats::qt(0.975, n - ncol(X)) * own$se
  row[grep("^old_", names(row))] <-
    c(own$estimate, own$estimate - half, own$estimate + half, check(fit_many_hc3(random, X), own))
  control <- wb_control(lc, up, down)
  f <- wb_core(wb_score(m, up, down), X)
  row[grep("^new_", names(row))] <-
    c(f$estimate, f$ci_low, f$ci_high, check(wb_fit_many(random - control, X), f))
  row
}

# Each finished scenario is saved, so an interrupted run can be resumed.
parts <- paste0(out, ".", reps, ".parts")
dir.create(parts, showWarnings = FALSE)
all <- lapply(seq_along(S), function(i) {
  part <- file.path(parts, paste0(S[[i]]$name, ".rds"))
  if (file.exists(part)) return(readRDS(part))
  t0 <- proc.time()[["elapsed"]]
  x <- parallel::mclapply(seq_len(reps), function(r) one(S[[i]], i, r), mc.cores = cores)
  bad <- !vapply(x, is.data.frame, NA)
  if (any(bad)) stop("replicate failed: ", as.character(x[[which(bad)[1]]]))
  cat(S[[i]]$name, round(proc.time()[["elapsed"]] - t0), "s\n")
  x <- do.call(rbind, x)
  saveRDS(x, paste0(part, ".tmp"))
  file.rename(paste0(part, ".tmp"), part)
  x
})
write.table(do.call(rbind, all), out, sep = "\t", quote = FALSE, row.names = FALSE)

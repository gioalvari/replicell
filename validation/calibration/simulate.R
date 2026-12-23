# Calibration of the full analysis on real donors (see PROTOCOL.md).
# Run from the repository root:
#   Rscript --vanilla validation/calibration/simulate.R DATA_DIR OUT_TSV [REPS] [CORES]
# Every replicate calls the shipped functions: signature_score, wb_core and
# wb_specificity.
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")
args <- commandArgs(TRUE)
dir <- args[1]; out <- args[2]
reps <- if (length(args) > 2L) as.integer(args[3]) else 2000L
cores <- if (length(args) > 3L) as.integer(args[4]) else max(1L, parallel::detectCores() - 2L)
SEED <- 20261225L
MAX_LEVERAGE <- 0.99 # as in src/replicell/workbench/inputs.py

read_counts <- function(f) as.matrix(read.delim(file.path(dir, f), row.names = 1, check.names = FALSE))
donors <- read.delim(file.path(dir, "donors.tsv"))
counts <- list(all = read_counts("counts.tsv"), "50" = read_counts("cells50.tsv"),
               "200" = read_counts("cells200.tsv"))
sig <- read.delim("examples/heart-dcm/signature.tsv")
sig <- sig[sig$gene %in% rownames(counts$all), ]
UP <- sig$gene[sig$direction == "up"]; DOWN <- sig$gene[sig$direction == "down"]

design <- function(case, who, covariates) {
  X <- cbind("(Intercept)" = 1, case = case)
  if (covariates) X <- cbind(X, cov1 = donors$age[who], cov2 = donors$male[who])
  X
}

# Full donor data must give the published primary estimate.
want <- read.delim(file.path(dir, "expected.tsv"))
got <- wb_core(signature_score(counts$all, UP, DOWN), design(donors$case, seq_len(nrow(donors)), TRUE))
stopifnot(abs(got$estimate - want$estimate) < 1e-9, abs(got$se - want$se) < 1e-9)

scenario <- function(name, n1, n0 = n1, effect = 0, covariates = TRUE, small = FALSE,
                     cells1 = "all", cells0 = "all", cohorts = 1L)
  list(name = name, n1 = n1, n0 = n0, effect = effect, covariates = covariates,
       small = small, cells1 = cells1, cells0 = cells0, cohorts = cohorts)
S <- c(
  lapply(c(4, 6, 10, 20), function(n) scenario(paste0("null-", n), n)),
  list(scenario("null-4-no-covariates", 4, covariates = FALSE),
       scenario("null-6-vs-20", 6, 20),
       scenario("null-6-small-signature", 6, small = TRUE),
       scenario("null-10-small-signature", 10, small = TRUE),
       scenario("null-10-cells-50-vs-50", 10, cells1 = "50", cells0 = "50"),
       scenario("null-10-cells-50-vs-200", 10, cells1 = "50", cells0 = "200")),
  unlist(lapply(c(0.5, 1), function(e) lapply(c(4, 6, 10, 20), function(n)
    scenario(paste0("effect-", e, "-", n), n, effect = e))), recursive = FALSE),
  list(scenario("cohorts-3x6", 6, covariates = FALSE, cohorts = 3L),
       scenario("cohorts-5x4", 4, covariates = FALSE, cohorts = 5L)))

one <- function(s, i, r) {
  set.seed(SEED + 100000L * i + r)
  pool <- which(donors$case == 1)
  sampled <- s$cells1 != "all"
  if (sampled) pool <- pool[paste0(donors$donor[pool], ".1") %in% colnames(counts[["50"]])]
  n <- s$n1 + s$n0
  who <- sample(pool, n * s$cohorts)
  case <- rep(c(1, 0), c(s$n1, s$n0))
  up <- UP; down <- DOWN
  if (s$small) { up <- sample(UP, 40); down <- sample(DOWN, 20) }
  rows <- lapply(seq_len(s$cohorts), function(k) {
    w <- who[(k - 1L) * n + seq_len(n)]
    X <- design(case, w, s$covariates)
    row <- data.frame(scenario = s$name, rep = r, cohort = k, status = "refused",
                      estimate = NA, se = NA, df = NA, ci_low = NA, ci_high = NA,
                      p_random = NA, depth_low = NA, depth_high = NA)
    q <- qr(X)
    if (q$rank < ncol(X) || max(rowSums(qr.Q(q)^2)) >= MAX_LEVERAGE) return(row)
    if (sampled) {
      id <- paste0(donors$donor[w], ".", sample.int(10L, n, replace = TRUE))
      m <- cbind(counts[[s$cells1]][, id[case == 1]], counts[[s$cells0]][, id[case == 0]])
    } else m <- counts$all[, w]
    if (s$effect > 0) { # binomial thinning: true log2 changes of +-effect/2
      p <- 2^(-s$effect / 2)
      thin <- function(x) { x[] <- rbinom(length(x), as.vector(x), p); x }
      m[up, case == 0] <- thin(m[up, case == 0])
      m[down, case == 1] <- thin(m[down, case == 1])
    }
    score <- signature_score(m, up, down)
    f <- wb_core(score, X)
    row$status <- "ok"
    row[names(f)] <- f
    if (s$cohorts == 1L) {
      sp <- wb_specificity(list(counts = m, up = up, down = down),
                           function(Y) wb_fit_many(Y, X), f$df, f)
      if (sp$status == "ok") row$p_random <- (1 + sp$ge) / (1 + sp$n_sets)
    }
    if (sampled) {
      z <- log(colSums(m))
      a <- wb_try_fit(score, cbind(X, extra = z - mean(z)))
      if (!is.null(a)) { row$depth_low <- a$ci_low; row$depth_high <- a$ci_high }
    }
    row
  })
  do.call(rbind, rows)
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

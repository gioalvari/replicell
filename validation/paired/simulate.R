# Real paired validation on Gong et al. 2025 (Sound Life) Day 0 vs Day 7 (see PROTOCOL.md).
# Run from the repository root:
#   Rscript --vanilla validation/paired/simulate.R DATA_DIR OUT_DIR [REPS] [CORES] [SEED]
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")
# Load paired_score.R functions without running its workbench loader or pr_main
invisible(lapply(parse("stats/paired_score.R"), function(e) {
  if (length(e) == 3L && identical(e[[1]], as.name("<-")))
    eval(e, globalenv())
}))

args <- commandArgs(TRUE)
dir <- args[1]; out_dir <- args[2]
arg <- function(i, default) if (length(args) >= i) as.integer(args[i]) else default
reps <- arg(3L, 2000L)
cores <- arg(4L, max(1L, parallel::detectCores() - 2L))
SEED <- arg(5L, 20261237L)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_counts <- function(f) as.matrix(read.delim(file.path(dir, f), row.names = 1, check.names = FALSE))
pairs <- read.delim(file.path(dir, "pairs.tsv"))
donors_all <- sort(unique(pairs$donor))
counts <- list(
  all = read_counts("counts.tsv"),
  "50" = read_counts("cells50.tsv"),
  "200" = read_counts("cells200.tsv"),
  "400" = read_counts("cells400.tsv")
)
donors_sub <- sort(unique(sub("_v[01]\\.[0-9]+$", "", colnames(counts[["400"]]))))
sig <- read.delim("validation/blood/signature.tsv")
sig <- sig[sig$gene %in% rownames(counts$all), ]
UP <- sig$gene[sig$direction == "up"]; DOWN <- sig$gene[sig$direction == "down"]

scenario <- function(name, n, effect = 0, c1 = "all", c0 = "all")
  list(name = name, n = n, effect = effect, c1 = c1, c0 = c0)

S <- list(
  scenario("null-6", 6),
  scenario("null-10", 10),
  scenario("null-20", 20),
  scenario("null-40", 40),
  scenario("null-10-cells-50-200", 10, c1 = "50", c0 = "200"),
  scenario("null-10-cells-50-400", 10, c1 = "50", c0 = "400"),
  scenario("null-10-cells-200-400", 10, c1 = "200", c0 = "400"),
  scenario("effect-0.5-6", 6, effect = 0.5),
  scenario("effect-0.5-10", 10, effect = 0.5),
  scenario("effect-0.5-20", 20, effect = 0.5),
  scenario("effect-1-6", 6, effect = 1),
  scenario("effect-1-10", 10, effect = 1),
  scenario("effect-1-20", 20, effect = 1),
  scenario("effect-1-10-cells-50-200", 10, effect = 1, c1 = "50", c0 = "200")
)

thin_mat <- function(x, p) { x[] <- rbinom(length(x), as.vector(x), p); x }

fit_fast <- function(m, case_col, ctrl_col) {
  dd <- pr_diffs(m, UP, DOWN, case_col, ctrl_col)
  n <- length(dd); est <- mean(dd); se <- stats::sd(dd) / sqrt(n)
  q <- stats::qt(0.975, n - 1L)
  c(est, se, est - q * se, est + q * se)
}

build_pair_matrix <- function(s) {
  pool <- if (s$c1 == "all") donors_all else donors_sub
  who <- sample(pool, s$n)
  flip <- sample(c(0L, 1L), s$n, replace = TRUE)
  v_case <- flip; v_ctrl <- 1L - flip
  if (s$c1 == "all") {
    m <- cbind(counts$all[, paste0(who, "_v", v_case), drop = FALSE],
               counts$all[, paste0(who, "_v", v_ctrl), drop = FALSE])
  } else {
    d1 <- sample.int(10L, s$n, replace = TRUE)
    d0 <- sample.int(10L, s$n, replace = TRUE)
    m <- cbind(counts[[s$c1]][, paste0(who, "_v", v_case, ".", d1), drop = FALSE],
               counts[[s$c0]][, paste0(who, "_v", v_ctrl, ".", d0), drop = FALSE])
  }
  case_col <- seq_len(s$n); ctrl_col <- s$n + seq_len(s$n)
  if (s$effect > 0) {
    p <- 2^(-s$effect / 2)
    m[UP, ctrl_col] <- thin_mat(m[UP, ctrl_col, drop = FALSE], p)
    m[DOWN, case_col] <- thin_mat(m[DOWN, case_col, drop = FALSE], p)
  }
  list(m = m, case = case_col, control = ctrl_col)
}

one <- function(s, i, r) {
  set.seed(SEED + 100000L * i + r)
  obj <- build_pair_matrix(s)
  raw_fit <- fit_fast(obj$m, obj$case, obj$control)
  eq_m <- pr_equalise(obj$m, obj$case, obj$control, seed = NULL)
  eq_fit <- fit_fast(eq_m, obj$case, obj$control)
  data.frame(scenario = s$name, rep = r,
             eq_est = eq_fit[1], eq_se = eq_fit[2], eq_low = eq_fit[3], eq_high = eq_fit[4],
             raw_est = raw_fit[1], raw_se = raw_fit[2], raw_low = raw_fit[3], raw_high = raw_fit[4])
}

parts <- file.path(out_dir, paste0("parts.", reps))
dir.create(parts, showWarnings = FALSE)
all_rows <- lapply(seq_along(S), function(i) {
  part <- file.path(parts, paste0(S[[i]]$name, ".rds"))
  if (file.exists(part)) return(readRDS(part))
  t0 <- proc.time()[["elapsed"]]
  x <- parallel::mclapply(seq_len(reps), function(r) one(S[[i]], i, r), mc.cores = cores)
  bad <- !vapply(x, is.data.frame, NA)
  if (any(bad)) stop("replicate failed: ", as.character(x[[which(bad)[1]]]))
  cat(S[[i]]$name, round(proc.time()[["elapsed"]] - t0), "s\n")
  x <- do.call(rbind, x)
  saveRDS(x, paste0(part, ".tmp")); file.rename(paste0(part, ".tmp"), part)
  x
})
write.table(do.call(rbind, all_rows), file.path(out_dir, "replicates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Part B: thinning-seed sensitivity on 200 real studies x 50 seeds (scaled if reps < 2000)
n_studies <- min(200L, reps)
n_seeds <- if (reps >= 2000L) 50L else 10L
seed_scenarios <- list(
  scenario("seed-null-all", 10, effect = 0, c1 = "all", c0 = "all"),
  scenario("seed-null-50-200", 10, effect = 0, c1 = "50", c0 = "200"),
  scenario("seed-effect-all", 10, effect = 1, c1 = "all", c0 = "all"),
  scenario("seed-effect-50-200", 10, effect = 1, c1 = "50", c0 = "200")
)
one_seed_study <- function(s, idx, r) {
  set.seed(SEED + 9000000L + 100000L * idx + r)
  obj <- build_pair_matrix(s)
  fits <- vapply(seq_len(n_seeds), function(sd) {
    eq_m <- pr_equalise(obj$m, obj$case, obj$control, seed = 1000L + sd)
    fit_fast(eq_m, obj$case, obj$control)
  }, numeric(4))
  verdict <- ifelse(fits[3, ] > 0, 1L, ifelse(fits[4, ] < 0, -1L, 0L))
  data.frame(scenario = s$name, study = r,
             mean_est = mean(fits[1, ]), sd_est = stats::sd(fits[1, ]),
             mean_se = mean(fits[2, ]), ratio = stats::sd(fits[1, ]) / mean(fits[2, ]),
             flips = as.integer(length(unique(verdict)) > 1L))
}
t0 <- proc.time()[["elapsed"]]
seed_rows <- unlist(lapply(seq_along(seed_scenarios), function(idx) {
  parallel::mclapply(seq_len(n_studies), function(r) one_seed_study(seed_scenarios[[idx]], idx, r),
                     mc.cores = cores)
}), recursive = FALSE)
cat("seed-sensitivity", round(proc.time()[["elapsed"]] - t0), "s\n")
write.table(do.call(rbind, seed_rows), file.path(out_dir, "seed_sensitivity.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Part C: descriptive unflipped Day 7 minus Day 0 across all 89 real pairs
d_all <- donors_all
m_un <- cbind(counts$all[, paste0(d_all, "_v1"), drop = FALSE],
              counts$all[, paste0(d_all, "_v0"), drop = FALSE])
n_all <- length(d_all)
eq_un <- pr_equalise(m_un, seq_len(n_all), n_all + seq_len(n_all))
u_fit <- fit_fast(eq_un, seq_len(n_all), n_all + seq_len(n_all))
write.table(data.frame(n_pairs = n_all, estimate = u_fit[1], se = u_fit[2],
                       ci_low = u_fit[3], ci_high = u_fit[4]),
            file.path(out_dir, "unflipped.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Test deterministic background-adjusted score (wb_score) on real longitudinal pairs
# (see PROTOCOL-2.md). No random thinning.
# Run from the repository root:
#   Rscript --vanilla validation/paired/simulate-control.R DATA_DIR OUT_DIR [REPS] [CORES] [SEED]
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")

args <- commandArgs(TRUE)
dir <- args[1]; out_dir <- args[2]
arg <- function(i, default) if (length(args) >= i) as.integer(args[i]) else default
reps <- arg(3L, 2000L)
cores <- arg(4L, max(1L, parallel::detectCores() - 2L))
SEED <- arg(5L, 20261238L)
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

fit_control <- function(m, case_col, ctrl_col) {
  s <- wb_score(m, UP, DOWN)
  dd <- unname(s[case_col] - s[ctrl_col])
  n <- length(dd); est <- mean(dd); se <- stats::sd(dd) / sqrt(n)
  q <- stats::qt(0.975, n - 1L)
  c(est, se, est - q * se, est + q * se)
}

one <- function(s, i, r) {
  set.seed(SEED + 100000L * i + r)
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
  f <- fit_control(m, case_col, ctrl_col)
  data.frame(scenario = s$name, rep = r, est = f[1], se = f[2], low = f[3], high = f[4])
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

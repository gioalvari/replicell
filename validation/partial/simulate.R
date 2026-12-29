# Signatures that replicate only in part (see PROTOCOL.md).
# Run from the repository root:
#   Rscript --vanilla validation/partial/simulate.R DATA_DIR SIGNATURE SEED OUT_TSV [SHARE] [CORES]
# BALANCED=1 runs the follow-up in PROTOCOL-2.md.
# SHARE scales the number of repeats (1 = protocol; smaller for trials).
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")
args <- commandArgs(TRUE)
dir <- args[1]; SEED <- as.integer(args[3]); out <- args[4]
share <- if (length(args) > 4L) as.numeric(args[5]) else 1
cores <- if (length(args) > 5L) as.integer(args[6]) else max(1L, parallel::detectCores() - 2L)

donors <- read.delim(file.path(dir, "donors.tsv"))
counts <- as.matrix(read.delim(file.path(dir, "counts.tsv"), row.names = 1, check.names = FALSE))
sig <- read.delim(args[2])
sig <- sig[sig$gene %in% rownames(counts), ]
UP <- sig$gene[sig$direction == "up"]; DOWN <- sig$gene[sig$direction == "down"]
BACKGROUND <- setdiff(rownames(counts), sig$gene)
POOL <- which(donors$case == 1)

# right / wrong: share of signature genes that change as published / the other way.
# size: mean change of those genes (log2). equal: all by the same amount.
# background: share of the other genes that change, up or down at random.
shape <- function(name, right, size, wrong = 0, equal = FALSE, background = 0, reps = 1000L)
  lapply(c(6, 10, 20), function(n)
    list(name = paste0(name, "-", n), n = n, right = right, wrong = wrong, size = size,
         equal = equal, background = background, reps = reps))
S <- c(
  # Same average change (0.5 per gene), different shapes.
  shape("uniform", 1, 0.5, equal = TRUE),
  shape("varied", 1, 0.5),
  shape("half-strong", 0.5, 1),
  shape("quarter-strong", 0.25, 2),
  shape("some-opposite", 0.75, 1, wrong = 0.25),
  # Only some genes replicate, each with the same average change.
  shape("replicates-75", 0.75, 0.5),
  shape("replicates-50", 0.5, 0.5),
  shape("replicates-25", 0.25, 0.5),
  # No net replication.
  shape("mixed", 0.25, 0.5, wrong = 0.25, reps = 2000L),
  shape("mixed-background", 0.25, 0.5, wrong = 0.25, background = 0.5, reps = 2000L))

BALANCED <- nzchar(Sys.getenv("BALANCED"))
if (BALANCED) S <- Filter(function(s) s$right == s$wrong, S)

# Change of each gene in the published direction; gamma sizes, shape 2.
draw <- function(genes, right, wrong, size, equal) {
  k <- length(genes)
  sign <- rep(0, k)
  hit <- sample.int(k, round(k * (right + wrong)))
  sign[hit] <- rep(c(1, -1), c(round(k * right), length(hit) - round(k * right)))
  d <- sign * (if (equal) size else stats::rgamma(k, shape = 2, scale = size / 2))
  if (BALANCED && right == wrong) # the two directions cancel exactly
    d[d < 0] <- d[d < 0] * sum(d[d > 0]) / -sum(d[d < 0])
  d
}

# Binomial thinning: `change` is the log2 change, cases minus controls.
thin <- function(m, genes, change, case) {
  i <- match(genes, rownames(m))
  p <- outer(change, case, function(d, z) 2^-pmax(ifelse(z == 1, -d, d), 0))
  x <- m[i, , drop = FALSE]
  x[] <- rbinom(length(x), as.vector(x), as.vector(p))
  m[i, ] <- x
  m
}

one <- function(s, i, r) {
  set.seed(SEED + 100000L * i + r)
  who <- sample(POOL, 2 * s$n)
  case <- rep(c(1, 0), each = s$n)
  X <- cbind("(Intercept)" = 1, case = case)
  up <- draw(UP, s$right, s$wrong, s$size, s$equal)
  down <- draw(DOWN, s$right, s$wrong, s$size, s$equal)
  m <- thin(counts[, who], c(UP, DOWN), c(up, -down), case)
  if (s$background > 0)
    m <- thin(m, BACKGROUND,
              draw(BACKGROUND, s$background / 2, s$background / 2, s$size, FALSE), case)
  lc <- signature_logcpm(m)
  iu <- match(UP, rownames(lc)); id <- match(DOWN, rownames(lc))
  control <- wb_control(lc, UP, DOWN)
  f <- wb_core(wb_score(m, UP, DOWN), X)
  random_high <- random_low <- NA_real_
  if (s$right == s$wrong && !BALANCED) { # the slow random-gene check, only without net replication
    sets <- wb_null_sets(rowMeans(lc), iu, id, WB_NULL_SETS)
    if (is.null(sets)) stop("no sets")
    random <- vapply(seq_len(WB_NULL_SETS), function(k)
      colMeans(lc[sets$up[, k], , drop = FALSE]) - colMeans(lc[sets$down[, k], , drop = FALSE]),
      numeric(2 * s$n))
    g <- wb_fit_many(random - control, X)
    # As wb_specificity, in both directions.
    centre <- mean(g$estimate)
    t0 <- (f$estimate - centre) / f$se
    tc <- (g$estimate - centre) / g$se
    random_high <- (1 + sum(tc >= t0)) / (1 + WB_NULL_SETS)
    random_low <- (1 + sum(tc <= t0)) / (1 + WB_NULL_SETS)
  }
  data.frame(scenario = s$name, rep = r, applied = mean(up) + mean(down),
             estimate = f$estimate, low = f$ci_low, high = f$ci_high,
             random_high = random_high, random_low = random_low)
}

# Each finished scenario is saved, so an interrupted run can be resumed.
parts <- paste0(out, ".", share, ".parts")
dir.create(parts, showWarnings = FALSE)
all <- lapply(seq_along(S), function(i) {
  part <- file.path(parts, paste0(S[[i]]$name, ".rds"))
  if (file.exists(part)) return(readRDS(part))
  t0 <- proc.time()[["elapsed"]]
  x <- parallel::mclapply(seq_len(ceiling(S[[i]]$reps * share)), function(r) one(S[[i]], i, r),
                          mc.cores = cores)
  bad <- !vapply(x, is.data.frame, NA)
  if (any(bad)) stop("replicate failed: ", as.character(x[[which(bad)[1]]]))
  cat(S[[i]]$name, round(proc.time()[["elapsed"]] - t0), "s\n")
  x <- do.call(rbind, x)
  saveRDS(x, paste0(part, ".tmp"))
  file.rename(paste0(part, ".tmp"), part)
  x
})
write.table(do.call(rbind, all), out, sep = "\t", quote = FALSE, row.names = FALSE)

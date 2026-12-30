# Replicell v0.9 and existing methods on the same random splits (see PROTOCOL-v09.md).
# Run from the repository root:
#   Rscript --vanilla validation/methods/simulate-v09.R DATA_DIR OUT_TSV [REPS] [CORES] [SEED]
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")
suppressPackageStartupMessages(library(limma))
args <- commandArgs(TRUE)
dir <- args[1]; out <- args[2]
arg <- function(i, default) if (length(args) >= i) as.integer(args[i]) else default
reps <- arg(3L, 2000L)
cores <- arg(4L, max(1L, parallel::detectCores() - 2L))
SEED <- arg(5L, 20261235L)

read_tsv <- function(f, ...) read.delim(file.path(dir, f), check.names = FALSE, ...)
read_counts <- function(f) as.matrix(read_tsv(f, row.names = 1))
counts <- list(all = read_counts("counts.tsv"), "50" = read_counts("cells50.tsv"),
               "200" = read_counts("cells200.tsv"))
scores <- read_tsv("scores.tsv")
by_donor <- split(seq_len(nrow(scores)), scores$donor)
draws <- read_tsv("draws.tsv")
by_draw <- lapply(split(draws, draws$size), function(d) split(d$cell, d$draw))
sig <- read.delim("examples/heart-dcm/signature.tsv")
sig <- sig[sig$gene %in% rownames(counts$all), ]
UP <- sig$gene[sig$direction == "up"]; DOWN <- sig$gene[sig$direction == "down"]

scenario <- function(name, n, effect = 0, uneven = FALSE)
  list(name = name, n = n, effect = effect, uneven = uneven)
N <- c(4, 6, 10, 20)
S <- c(lapply(N, function(n) scenario(paste0("null-", n), n)),
       list(scenario("null-10-cells-50-vs-200", 10, uneven = TRUE)),
       unlist(lapply(c(0.5, 1), function(e) lapply(N, function(n)
         scenario(paste0("effect-", e, "-", n), n, e))), recursive = FALSE))

# Two-sided p-value and direction (+1 when cases are higher).
result <- function(method, p, sign)
  data.frame(method = method, p = p, sign = sign)

one <- function(s, i, r) {
  set.seed(SEED + 100000L * i + r)
  pool <- colnames(counts$all)
  if (s$uneven) pool <- pool[paste0(pool, ".1") %in% colnames(counts[["50"]])]
  who <- sample(pool, 2 * s$n)
  case <- rep(c(1, 0), each = s$n)
  if (s$uneven) {
    who <- paste0(who, ".", sample.int(10L, length(who), replace = TRUE))
    m <- cbind(counts[["50"]][, who[case == 1]], counts[["200"]][, who[case == 0]])
    cells <- c(by_draw[["50"]][who[case == 1]], by_draw[["200"]][who[case == 0]])
  } else {
    m <- counts$all[, who]
    cells <- by_donor[who]
  }
  if (s$effect > 0) {
    p <- 2^(-s$effect / 2)
    thin <- function(x) { x[] <- rbinom(length(x), as.vector(x), p); x }
    m[UP, case == 0] <- thin(m[UP, case == 0])
    m[DOWN, case == 1] <- thin(m[DOWN, case == 1])
  }
  X <- cbind("(Intercept)" = 1, case = case)
  two_sample <- function(y) {
    t <- unname(stats::t.test(y[case == 1], y[case == 0], var.equal = TRUE)$statistic)
    c(2 * stats::pt(-abs(t), length(y) - 2), sign(t))
  }

  # Replicell v0.9 (background-adjusted score, HC2 + Satterthwaite df)
  # and the same score with an ordinary two-sample t test
  lc <- signature_logcpm(m)
  control <- wb_control(lc, UP, DOWN)
  score <- colMeans(lc[UP, , drop = FALSE]) - colMeans(lc[DOWN, , drop = FALSE]) - control
  f <- wb_core(score, X)
  p_rep <- 2 * stats::pt(-abs(f$estimate / f$se), f$df)
  stopifnot((p_rep <= 0.05) == (f$ci_low >= 0 || f$ci_high <= 0))
  t0 <- two_sample(score)
  sp <- wb_specificity(list(counts = m, up = UP, down = DOWN),
                       function(Y) wb_fit_many(Y, X), f$df, f, control)
  stopifnot(sp$status == "ok")
  high <- (1 + sp$ge) / (1 + sp$n_sets); low <- (1 + sp$le) / (1 + sp$n_sets)

  # Nucleus scores
  values <- lapply(seq_along(cells), function(k)
    scores[[paste0(if (case[k] == 1) "case_" else "control_", s$effect)]][cells[[k]]])
  x1 <- unlist(values[case == 1]); x0 <- unlist(values[case == 0])
  w <- stats::wilcox.test(x1, x0, exact = FALSE)
  mean1 <- two_sample(vapply(values, mean, 0))

  # limma
  y <- edgeR::DGEList(m)
  y <- y[edgeR::filterByExpr(y, X), , keep.lib.sizes = FALSE]
  v <- voom(edgeR::normLibSizes(y), X)
  sign_of <- setNames(rep(c(1, -1), c(length(UP), length(DOWN))), c(UP, DOWN))
  hit <- intersect(rownames(v), names(sign_of))
  fr <- fry(v, data.frame(hit, sign_of[hit]), X, contrast = 2)
  flip <- v
  minus <- intersect(DOWN, hit)
  flip$E[minus, ] <- -flip$E[minus, ]
  ca <- camera(flip, match(hit, rownames(v)), X, contrast = 2)
  ce <- camera(flip, match(hit, rownames(v)), X, contrast = 2, inter.gene.cor = NA)
  way <- function(z) if (z$Direction == "Up") 1 else -1

  res <- rbind(
    result("replicell", p_rep, sign(f$estimate)),
    result("ordinary_t", t0[1], t0[2]),
    result("cell_test", w$p.value, if (w$statistic > length(x1) * length(x0) / 2) 1 else -1),
    result("cell_mean", mean1[1], mean1[2]),
    result("fry", fr$PValue, way(fr)),
    result("replicell_random", min(1, 2 * min(high, low)), if (high < low) 1 else -1),
    result("camera", ca$PValue, way(ca)),
    result("camera_estimated", ce$PValue, way(ce)))
  if (any(!is.finite(res$p))) stop("missing p-value")
  cbind(scenario = s$name, rep = r, genes = length(hit), res)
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

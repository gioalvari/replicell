# Confirmation of the centred random-gene check (see PROTOCOL.md).
# Run from the repository root:
#   Rscript --vanilla validation/random-sets/simulate.R DATA_DIR OUT_TSV [REPS] [CORES]
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")
# Only this function of the paired script: the file cannot be sourced from here.
paired <- parse("stats/paired_score.R")
eval(Filter(function(e) length(e) == 3L && identical(e[[2]], quote(pr_fit_many)), paired)[[1]])
args <- commandArgs(TRUE)
dir <- args[1]; out <- args[2]
reps <- if (length(args) > 2L) as.integer(args[3]) else 2000L
cores <- if (length(args) > 3L) as.integer(args[4]) else max(1L, parallel::detectCores() - 2L)
SEED <- if (nzchar(Sys.getenv("PILOT"))) 1L else 20261227L
MAX_LEVERAGE <- 0.99

read_counts <- function(f) as.matrix(read.delim(file.path(dir, f), row.names = 1, check.names = FALSE))
donors <- read.delim(file.path(dir, "donors.tsv"))
sizes <- c("50", "75", "100", "200", "400")
counts <- c(list(all = read_counts("counts.tsv")),
            setNames(lapply(sizes, function(s) read_counts(paste0("cells", s, ".tsv"))), sizes))
sig <- read.delim("examples/heart-dcm/signature.tsv")
sig <- sig[sig$gene %in% rownames(counts$all), ]
UP <- sig$gene[sig$direction == "up"]; DOWN <- sig$gene[sig$direction == "down"]

scenario <- function(name, cells1 = "all", cells0 = "all", n1 = 10, n0 = n1, effect = 0,
                     small = FALSE, half = FALSE, paired = FALSE)
  list(name = name, cells1 = cells1, cells0 = cells0, n1 = n1, n0 = n0, effect = effect,
       small = small, half = half, paired = paired)
S <- list(
  scenario("null-50-50", "50", "50"), scenario("null-50-75", "50", "75"),
  scenario("null-50-100", "50", "100"), scenario("null-50-200", "50", "200"),
  scenario("null-50-400", "50", "400"), scenario("null-100-200", "100", "200"),
  scenario("null-200-400", "200", "400"),
  scenario("null-all-6", n1 = 6), scenario("null-all-10"),
  scenario("null-all-6-vs-20", n1 = 6, n0 = 20),
  scenario("null-half-reads", half = TRUE),
  scenario("null-small-signature-50-200", "50", "200", small = TRUE),
  scenario("null-paired-50-50", "50", "50", paired = TRUE),
  scenario("null-paired-50-200", "50", "200", paired = TRUE),
  scenario("effect-all", effect = 1), scenario("effect-50-200", "50", "200", effect = 1),
  scenario("effect-200-50", "200", "50", effect = 1))

thin <- function(x, p) { x[] <- rbinom(length(x), as.vector(x), p); x }

one <- function(s, i, r) {
  set.seed(SEED + 100000L * i + r)
  row <- data.frame(scenario = s$name, rep = r, status = "refused", estimate = NA, se = NA,
                    null_mean = NA, old_high = NA, old_low = NA, new_high = NA, new_low = NA)
  pool <- which(donors$case == 1)
  if (s$cells1 != "all")
    pool <- pool[paste0(donors$donor[pool], ".1") %in% colnames(counts[["50"]])]
  n <- s$n1 + s$n0
  case <- rep(c(1, 0), c(s$n1, s$n0))
  if (s$paired) {
    who <- rep(sample(pool, s$n1), 2L)
    draw <- c(replicate(s$n1, sample.int(10L, 2L)))
    draw <- c(draw[c(TRUE, FALSE)], draw[c(FALSE, TRUE)])
    fit <- pr_fit_many(list(case = seq_len(s$n1), control = s$n1 + seq_len(s$n1)))
  } else {
    who <- sample(pool, n)
    draw <- sample.int(10L, n, replace = TRUE)
    X <- cbind("(Intercept)" = 1, case = case, cov1 = donors$age[who], cov2 = donors$male[who])
    q <- qr(X)
    if (q$rank < ncol(X) || max(rowSums(qr.Q(q)^2)) >= MAX_LEVERAGE) return(row)
    fit <- function(Y) wb_fit_many(Y, X)
  }
  if (s$cells1 == "all") m <- counts$all[, who] else {
    id <- paste0(donors$donor[who], ".", draw)
    m <- cbind(counts[[s$cells1]][, id[case == 1]], counts[[s$cells0]][, id[case == 0]])
  }
  up <- UP; down <- DOWN
  if (s$small) { up <- sample(UP, 40); down <- sample(DOWN, 20) }
  if (s$half) m[, case == 1] <- thin(m[, case == 1], 0.5)
  if (s$effect > 0) {
    p <- 2^(-s$effect / 2)
    m[up, case == 0] <- thin(m[up, case == 0], p)
    m[down, case == 1] <- thin(m[down, case == 1], p)
  }
  lc <- signature_logcpm(m)
  iu <- match(up, rownames(lc)); id <- match(down, rownames(lc))
  score <- function(u, v) colMeans(lc[u, , drop = FALSE]) - colMeans(lc[v, , drop = FALSE])
  own <- fit(cbind(score(iu, id)))
  sets <- wb_null_sets(rowMeans(lc), iu, id, WB_NULL_SETS)
  if (is.null(sets)) { row$status <- "no sets"; return(row) }
  f <- fit(vapply(seq_len(WB_NULL_SETS), function(k) score(sets$up[, k], sets$down[, k]),
                  numeric(ncol(lc))))
  tail <- function(centre, sign)
    (1 + sum(sign * (f$estimate - centre) / f$se >= sign * (own$estimate - centre) / own$se)) /
      (1 + WB_NULL_SETS)
  centre <- mean(f$estimate)
  row$status <- "ok"
  row[c("estimate", "se", "null_mean")] <- c(own$estimate, own$se, centre)
  row[c("old_high", "old_low", "new_high", "new_low")] <-
    c(tail(0, 1), tail(0, -1), tail(centre, 1), tail(centre, -1))
  row
}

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

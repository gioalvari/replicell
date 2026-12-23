# Tests for stats/run_robustness.R on synthetic fixtures only.
# Run from repo root: ../replicell-r/env/bin/Rscript --vanilla stats/tests/test_robustness.R
# Requires stats/R/{score,model,sensitivity,secondary}.R.

script <- normalizePath("stats/run_robustness.R", mustWork = TRUE)
stats_dir <- dirname(script)
rscript <- file.path(R.home("bin"), "Rscript")

n_fail <- 0L
check <- function(name, cond) {
  if (isTRUE(cond)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}

work <- tempfile("robust-test-")
dir.create(work)
N_GENES <- 26936L
ensg <- sprintf("ENSG%011d", seq_len(N_GENES))
pid <- sprintf("P%02d", 1:34)

make_mapping <- function() {
  mt <- c(rep("exact", 66), rep("hgnc_previous", 4),
          rep("historical_gencode", 8), "absent_target")
  dir <- c(rep("up", 50), rep("down", 16), "up", rep("down", 3),
           rep("up", 7), "down", "up")
  sym <- sprintf("SYM%02d", 1:79)
  tgt <- ifelse(mt == "exact", sym, ifelse(mt == "absent_target", "", paste0(sym, "X")))
  data.frame(source_symbol = sym, direction = dir, stable_ensg = ensg[1:79],
             target_feature_name = tgt,
             gencode_versions = rep(c("v28;v32;v38", "v38"), length.out = 79),
             match_type = mt, include_primary = ifelse(mt == "absent_target", "0", "1"),
             include_exact66 = ifelse(mt == "exact", "1", "0"),
             stringsAsFactors = FALSE)
}
set.seed(3)
d <- data.frame(pseudonym = pid, diagnosis = rep(c("T2D", "ND"), each = 17),
                age = as.character(round(runif(34, 30, 70))),
                sex = rep(c("female", "male"), 17),
                chemistry = rep(c("v2", "v2", "v3"), length.out = 34),
                bmi_ev1 = sprintf("%.1f", runif(34, 20, 35)),
                bmi_h5ad = sprintf("%.1f", runif(34, 20, 35)),
                n_cells = as.character(c(rep(1863L, 33), 1871L)),
                stringsAsFactors = FALSE)
cen <- data.frame(pseudonym = pid, common_center = ifelse(1:34 %% 3 == 0, "0", "1"),
                  stringsAsFactors = FALSE)
set.seed(5)
x <- matrix(0, N_GENES, 34, dimnames = list(ensg, pid))
base <- matrix(rpois(600 * 34, 40), 600, 34)
base[1:58, d$diagnosis == "T2D"] <- base[1:58, d$diagnosis == "T2D"] + rpois(58 * 17, 15)
x[1:600, ] <- base
mp <- make_mapping()

write_tab <- function(df, path) {
  writeLines(c(paste(colnames(df), collapse = "\t"),
               do.call(paste, c(lapply(df, as.character), sep = "\t"))), path)
}
write_counts <- function(x, path) {
  write_tab(data.frame(stable_ensg = rownames(x), x, check.names = FALSE,
                       stringsAsFactors = FALSE), path)
}
tmp <- function(n) file.path(work, n)
fc <- tmp("counts.tsv"); fd <- tmp("donors.tsv"); fm <- tmp("mapping.tsv"); fz <- tmp("centers.tsv")
write_counts(x, fc); write_tab(d, fd); write_tab(mp, fm); write_tab(cen, fz)
# Shuffled donor and center row orders relative to count columns.
set.seed(9)
fds <- tmp("donors_s.tsv"); write_tab(d[sample(34), ], fds)
fzs <- tmp("centers_s.tsv"); write_tab(cen[sample(34), ], fzs)

run <- function(c = fc, dn = fd, m = fm, z = fz, out = NULL) {
  if (is.null(out)) { out <- tempfile("stage-", tmpdir = work); dir.create(out) }
  args <- c("--vanilla", shQuote(script), shQuote(c(c, dn, m, z, out)))
  so <- tempfile(tmpdir = work); se <- tempfile(tmpdir = work)
  st <- suppressWarnings(system2(rscript, args, stdout = so, stderr = se))
  r <- list(status = st, out = readLines(so), err = paste(readLines(se), collapse = "\n"),
            dir = out)
  unlink(c(so, se)); r
}
old <- setwd(work)

r <- run()
check("valid exit 0", r$status == 0L)
check("stdout empty", length(r$out) == 0L)
fs <- file.path(r$dir, "sensitivities.tsv"); fsec <- file.path(r$dir, "secondary.tsv")
check("only two outputs", identical(sort(list.files(r$dir, all.files = TRUE, no.. = TRUE)),
                                    c("secondary.tsv", "sensitivities.tsv")))
s <- read.delim(fs, colClasses = "character", na.strings = character(0))
check("sens header", identical(names(s), c("analysis", "status", "n_nd", "n_t2d",
  "estimate", "se", "df", "p_value", "ci_low", "ci_high", "conclusion")))
check("sens 41 rows", nrow(s) == 41L && sum(s$analysis == "loo") == 34L)
txt <- paste(readLines(fs), readLines(fsec), collapse = "\n")
check("no donor ids or quotes", !any(vapply(pid, grepl, logical(1), txt, fixed = TRUE)) &&
        !grepl("\"", txt))

# Reference: direct calls.
env <- new.env()
for (f in c("score.R", "model.R", "sensitivity.R", "secondary.R")) {
  sys.source(file.path(stats_dir, "R", f), envir = env)
}
dd <- data.frame(pseudonym = d$pseudonym, diagnosis = d$diagnosis, age = as.numeric(d$age),
                 sex = d$sex, chemistry = d$chemistry,
                 bmi_ev1 = suppressWarnings(as.numeric(d$bmi_ev1)),
                 bmi_h5ad = as.numeric(d$bmi_h5ad), n_cells = as.numeric(d$n_cells),
                 common_center = cen$common_center == "1", stringsAsFactors = FALSE)
ref <- env$run_sensitivities(x, dd, mp)
est <- suppressWarnings(as.numeric(s$estimate))
check("sens match reference", isTRUE(all.equal(est, ref$estimate, tolerance = 1e-12)))
sec <- read.delim(fsec, colClasses = "character", na.strings = character(0))
rsec <- env$run_secondary(x, dd, mp)
check("secondary header", identical(names(sec), c("stable_ensg", "direction", "testable",
                                                  "log2fc", "p_value", "fdr")))
check("secondary matches", identical(sec$stable_ensg, rsec$stable_ensg) &&
        isTRUE(all.equal(suppressWarnings(as.numeric(sec$log2fc)), rsec$log2fc,
                         tolerance = 1e-12)) &&
        all(sec$testable %in% c("TRUE", "FALSE")))

r2 <- run(dn = fds, z = fzs)
check("shuffled donors/centers identical", r2$status == 0L &&
        identical(readLines(fs), readLines(file.path(r2$dir, "sensitivities.tsv"))) &&
        identical(readLines(fsec), readLines(file.path(r2$dir, "secondary.tsv"))))

before <- c(readLines(fs), readLines(fsec))
r3 <- run(out = r$dir)
check("refuses overwrite", r3$status != 0L &&
        identical(before, c(readLines(fs), readLines(fsec))))

bad <- function(name, ..., leak = NULL) {
  rr <- run(...)
  ok <- rr$status != 0L && length(rr$out) == 0L && grepl("run_robustness:", rr$err) &&
    length(list.files(rr$dir, all.files = TRUE, no.. = TRUE)) == 0L
  if (!is.null(leak)) ok <- ok && !grepl(leak, rr$err, fixed = TRUE)
  check(paste("rejects", name), ok)
}
xc <- x[-1, ]; f <- tmp("c1.tsv"); write_counts(xc, f); bad("too few genes", c = f)
xc <- x; colnames(xc)[5] <- "ZZ99"; f <- tmp("c2.tsv"); write_counts(xc, f)
bad("unmatched pseudonym", c = f, leak = "ZZ99")
d2 <- d; d2$bmi_ev1[1] <- "abc"; f <- tmp("d1.tsv"); write_tab(d2, f); bad("bad bmi", dn = f)
d2 <- d; d2$bmi_h5ad[2] <- ""; f <- tmp("d3.tsv"); write_tab(d2, f); bad("missing bmi", dn = f)
d2 <- d; d2$diagnosis[1] <- "ND"; f <- tmp("d2.tsv"); write_tab(d2, f); bad("18 ND", dn = f)
z2 <- cen; z2$common_center[1] <- "yes"; f <- tmp("z1.tsv"); write_tab(z2, f); bad("bad center flag", z = f)
z2 <- cen[-1, ]; f <- tmp("z2.tsv"); write_tab(z2, f); bad("missing center", z = f)
z2 <- cen; z2$pseudonym[1] <- "QQ1"; f <- tmp("z3.tsv"); write_tab(z2, f); bad("center key", z = f, leak = "QQ1")
m2 <- mp; m2$include_exact66[1] <- "0"; f <- tmp("m1.tsv"); write_tab(m2, f); bad("exact66 flag", m = f)
m2 <- mp; m2$stable_ensg[3] <- "ENSG99999999999"; f <- tmp("m2.tsv"); write_tab(m2, f)
bad("mapped gene absent", m = f, leak = "ENSG99999999999")
rr <- run(out = tmp("no-such-dir")); check("rejects missing staging", rr$status != 0L)

setwd(old)
unlink(work, recursive = TRUE)
if (n_fail > 0L) { cat(n_fail, "test(s) failed\n"); quit(save = "no", status = 1L) }
cat("all tests passed\n")

# Tests for stats/run_primary.R on synthetic fixtures only.
# Run from repo root: ../replicell-r/env/bin/Rscript --vanilla stats/tests/test_primary.R
#
# The adapter is run as a subprocess from a temporary working directory,
# with fixtures written to a temporary directory that is removed at the end.

script <- normalizePath("stats/run_primary.R", mustWork = TRUE)
stats_dir <- dirname(script)
rscript <- file.path(R.home("bin"), "Rscript")

n_fail <- 0L
check <- function(name, cond) {
  if (isTRUE(cond)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}

work <- tempfile("primary-test-")
dir.create(work)

N_GENES <- 26936L
ensg <- sprintf("ENSG%011d", seq_len(N_GENES))
pid <- sprintf("P%02d", 1:34)

# Mapping: 66 exact (50/16), 4 hgnc_previous (1/3), 8 historical (7/1),
# 1 absent_target (up). The absent ENSG is present in counts on purpose:
# it must still be excluded.
make_mapping <- function() {
  mt <- c(rep("exact", 66), rep("hgnc_previous", 4),
          rep("historical_gencode", 8), "absent_target")
  dir <- c(rep("up", 50), rep("down", 16), "up", rep("down", 3),
           rep("up", 7), "down", "up")
  sym <- sprintf("SYM%02d", 1:79)
  tgt <- ifelse(mt == "exact", sym, ifelse(mt == "absent_target", "",
                                           paste0(sym, "X")))
  prim <- ifelse(mt == "absent_target", "0", "1")
  ex66 <- ifelse(mt == "exact", "1", "0")
  data.frame(source_symbol = sym, direction = dir, stable_ensg = ensg[1:79],
             target_feature_name = tgt,
             gencode_versions = rep(c("v28;v32;v38", "v38"), length.out = 79),
             match_type = mt, include_primary = prim, include_exact66 = ex66,
             stringsAsFactors = FALSE)
}

make_donors <- function() {
  set.seed(3)
  data.frame(pseudonym = pid, diagnosis = rep(c("T2D", "ND"), each = 17),
             age = as.character(round(runif(34, 30, 70))),
             sex = rep(c("female", "male"), 17),
             chemistry = rep(c("v2", "v2", "v3"), length.out = 34),
             bmi_ev1 = "", bmi_h5ad = "25.5",
             n_cells = as.character(c(rep(1863L, 33), 1871L)),
             stringsAsFactors = FALSE)
}

make_counts <- function(d) {
  set.seed(5)
  x <- matrix(0L, N_GENES, 34, dimnames = list(ensg, pid))
  t2d <- d$diagnosis == "T2D"
  base <- matrix(rpois(600 * 34, 40), 600, 34)
  base[1:58, t2d] <- base[1:58, t2d] + rpois(58 * 17, 15)
  x[1:600, ] <- base
  x[66, ] <- 0L  # a primary down gene with zero counts must be kept
  x
}

write_tab <- function(df, path) {
  lines <- c(paste(colnames(df), collapse = "\t"),
             do.call(paste, c(lapply(df, as.character), sep = "\t")))
  writeLines(lines, path, sep = "\n", useBytes = TRUE)
}
write_counts <- function(x, path) {
  df <- data.frame(stable_ensg = rownames(x), x, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write_tab(df, path)
}

run <- function(counts, donors, mapping) {
  out <- suppressWarnings(system2(rscript, c("--vanilla", shQuote(script),
                                             shQuote(counts), shQuote(donors),
                                             shQuote(mapping)),
                                  stdout = TRUE, stderr = FALSE))
  list(out = out, status = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}
run_err <- function(counts, donors, mapping) {
  out <- suppressWarnings(system2(rscript, c("--vanilla", shQuote(script),
                                             shQuote(counts), shQuote(donors),
                                             shQuote(mapping)),
                                  stdout = FALSE, stderr = TRUE))
  paste(out, collapse = "\n")
}

d <- make_donors()
x <- make_counts(d)
mp <- make_mapping()
fc <- file.path(work, "counts.tsv")
fd <- file.path(work, "donors.tsv")
fm <- file.path(work, "mapping.tsv")
write_counts(x, fc); write_tab(d, fd); write_tab(mp, fm)

old <- setwd(work)  # run outside the repository

# --- valid run --------------------------------------------------------------
r <- run(fc, fd, fm)
check("valid exit 0", r$status == 0L)
check("two stdout lines", length(r$out) == 2L)
check("header", identical(r$out[1], paste(c("estimate", "se", "df", "p_value",
                                            "ci_low", "ci_high", "conclusion"),
                                          collapse = "\t")))
row <- strsplit(r$out[2], "\t", fixed = TRUE)[[1]]
check("seven fields", length(row) == 7L)

# Reference: same functions called directly with the expected gene sets.
ref_env <- new.env()
sys.source(file.path(stats_dir, "R", "score.R"), envir = ref_env)
sys.source(file.path(stats_dir, "R", "model.R"), envir = ref_env)
xs <- x; storage.mode(xs) <- "double"
up <- mp$stable_ensg[mp$include_primary == "1" & mp$direction == "up"]
down <- mp$stable_ensg[mp$include_primary == "1" & mp$direction == "down"]
check("absent excluded from reference", !(ensg[79] %in% c(up, down)) &&
        length(up) == 58L && length(down) == 20L)
dd <- data.frame(pseudonym = d$pseudonym, diagnosis = d$diagnosis,
                 age = as.numeric(d$age), sex = d$sex, chemistry = d$chemistry,
                 stringsAsFactors = FALSE)
ref <- ref_env$fit_signature(ref_env$signature_score(xs, up, down), dd)
nums <- as.numeric(row[c(1, 2, 4, 5, 6)])
refv <- c(ref$estimate, ref$se, ref$p_value, ref$ci_low, ref$ci_high)
# R's text-to-number parser is not always correctly rounded, so compare the
# printed strings exactly and the parsed values with a tight tolerance.
check("numbers match reference", all(abs(nums - refv) <= 1e-12 * abs(refv)))
check("printed with 17 digits", identical(row[c(1, 2, 4, 5, 6)], sprintf("%.17g", refv)))
check("df is 29", row[3] == "29")
check("conclusion matches", row[7] == ref$conclusion &&
        row[7] %in% c("supported", "opposite", "inconclusive"))
check("full precision", nchar(gsub("[^0-9]", "", sub("e.*", "", row[1]))) >= 15L)

# Donor columns in a different order than donors.tsv: same result.
perm <- c(34:1)
fd2 <- file.path(work, "donors_perm.tsv")
write_tab(d[perm, ], fd2)
r2 <- run(fc, fd2, fm)
check("donor row order irrelevant", r2$status == 0L && identical(r2$out, r$out))

# Identifiers kept as text (no numeric coercion of pseudonyms).
dz <- d; dz$pseudonym <- sprintf("%03d", 1:34)
xz <- x; colnames(xz) <- dz$pseudonym
fcz <- file.path(work, "counts_z.tsv"); fdz <- file.path(work, "donors_z.tsv")
write_counts(xz, fcz); write_tab(dz, fdz)
rz <- run(fcz, fdz, fm)
check("leading-zero pseudonyms preserved", rz$status == 0L &&
        identical(rz$out, r$out))

# --- invalid cases ----------------------------------------------------------
bad <- function(name, counts = fc, donors = fd, mapping = fm, leak = NULL) {
  rr <- run(counts, donors, mapping)
  err <- run_err(counts, donors, mapping)
  ok <- rr$status != 0L && length(rr$out) == 0L && grepl("run_primary:", err)
  if (!is.null(leak)) ok <- ok && !grepl(leak, err, fixed = TRUE)
  check(paste("rejects", name), ok)
}
tmp <- function(name) file.path(work, name)

bad("wrong arg count", mapping = character(0))
bad("missing file", counts = tmp("nope.tsv"))

# counts
xc <- x[-1, ]; f <- tmp("c1.tsv"); write_counts(xc, f); bad("too few genes", counts = f)
xc <- x; rownames(xc)[2] <- rownames(xc)[1]; f <- tmp("c2.tsv"); write_counts(xc, f)
bad("duplicate gene", counts = f, leak = ensg[1])
xc <- x; rownames(xc)[3] <- "ENSG00000000003.5"; f <- tmp("c3.tsv"); write_counts(xc, f)
bad("versioned gene", counts = f)
xc <- x; colnames(xc)[2] <- colnames(xc)[1]; f <- tmp("c4.tsv"); write_counts(xc, f)
bad("duplicate donor column", counts = f, leak = pid[1])
xc <- x[, -34]; f <- tmp("c5.tsv"); write_counts(xc, f); bad("33 donors", counts = f)
xc <- x; colnames(xc)[5] <- "ZZ99"; f <- tmp("c6.tsv"); write_counts(xc, f)
bad("unmatched pseudonym", counts = f, leak = "ZZ99")
f <- tmp("c7.tsv"); l <- readLines(fc); l[1000] <- sub("\t0", "\t-1", l[1000])
writeLines(l, f); bad("negative count", counts = f)
f <- tmp("c8.tsv"); l <- readLines(fc); l[1000] <- sub("\t0", "\t1.5", l[1000])
writeLines(l, f); bad("non-integer count", counts = f)
f <- tmp("c9.tsv"); l <- readLines(fc); l[1000] <- sub("\t0$", "\t", l[1000])
writeLines(l, f); bad("empty count", counts = f)
f <- tmp("c10.tsv"); l <- readLines(fc); l[1] <- sub("^stable_ensg", "gene", l[1])
writeLines(l, f); bad("counts header", counts = f)
bad("primary gene absent from counts (removed row)", counts = {
  xr <- rbind(x[-5, ], x[5, , drop = FALSE]); rownames(xr)[N_GENES] <- "ENSG99999999999"
  f2 <- tmp("c12.tsv"); write_counts(xr, f2); f2
})

# donors
dd2 <- d; dd2$diagnosis[1] <- "PD"; f <- tmp("d1.tsv"); write_tab(dd2, f); bad("PD donor", donors = f)
dd2 <- d; dd2$diagnosis[1] <- "ND"; f <- tmp("d2.tsv"); write_tab(dd2, f); bad("18 ND", donors = f)
dd2 <- d; dd2$n_cells[1] <- "1864"; f <- tmp("d3.tsv"); write_tab(dd2, f); bad("n_cells sum", donors = f)
dd2 <- d; dd2$pseudonym[2] <- dd2$pseudonym[1]; f <- tmp("d4.tsv"); write_tab(dd2, f)
bad("duplicate pseudonym", donors = f, leak = pid[1])
dd2 <- d; dd2$age[3] <- ""; f <- tmp("d5.tsv"); write_tab(dd2, f); bad("missing age", donors = f)
dd2 <- d; dd2$sex[3] <- "F"; f <- tmp("d6.tsv"); write_tab(dd2, f); bad("bad sex", donors = f)
dd2 <- d[, -6]; f <- tmp("d7.tsv"); write_tab(dd2, f); bad("donor columns", donors = f)
dd2 <- d; dd2$pseudonym[4] <- " P04"; f <- tmp("d8.tsv"); write_tab(dd2, f); bad("whitespace", donors = f)
f <- tmp("d9.tsv"); writeLines(readLines(fd)[-35], f); bad("33 donor rows", donors = f)

# mapping
m2 <- mp; m2$source_symbol[2] <- m2$source_symbol[1]; f <- tmp("m1.tsv"); write_tab(m2, f)
bad("duplicate symbol", mapping = f, leak = "SYM01")
m2 <- mp; m2$stable_ensg[2] <- m2$stable_ensg[1]; f <- tmp("m2.tsv"); write_tab(m2, f)
bad("duplicate mapped ENSG", mapping = f)
m2 <- mp[-1, ]; f <- tmp("m3.tsv"); write_tab(m2, f); bad("78 symbols", mapping = f)
m2 <- mp; m2$direction[1] <- "down"; f <- tmp("m4.tsv"); write_tab(m2, f); bad("58/21 split", mapping = f)
m2 <- mp; m2$include_primary[79] <- "1"; f <- tmp("m5.tsv"); write_tab(m2, f); bad("flag mismatch", mapping = f)
m2 <- mp; m2$stable_ensg[3] <- "ENSG99999999999"; f <- tmp("m6.tsv"); write_tab(m2, f)
bad("mapped ENSG not in counts", mapping = f, leak = "ENSG99999999999")
m2 <- mp; m2$target_feature_name[1] <- ""; f <- tmp("m7.tsv"); write_tab(m2, f)
bad("empty target for mapped row", mapping = f)
m2 <- mp; m2$match_type[1] <- "fuzzy"; f <- tmp("m8.tsv"); write_tab(m2, f); bad("match_type", mapping = f)
m2 <- mp[, -8]; f <- tmp("m9.tsv"); write_tab(m2, f); bad("mapping header", mapping = f)
m2 <- mp; m2$include_primary[1] <- "true"; f <- tmp("m10.tsv"); write_tab(m2, f)
bad("include_primary not '1'", mapping = f)
f <- tmp("m11.tsv"); l <- readLines(fm); writeLines(sub("\n", "\r\n", paste0(l, "\r")), f)
bad("CRLF", mapping = f)

# Absent-target ENSG not in counts is fine (only primary genes must be present).
xa <- x; rownames(xa)[79] <- "ENSG99999999998"
fa <- tmp("c_absent.tsv"); write_counts(xa, fa)
ra <- run(fa, fd, fm)
check("absent target missing from counts accepted", ra$status == 0L &&
        identical(ra$out, r$out))

# No files written by the adapter next to the inputs or in cwd.
before <- sort(list.files(work, recursive = TRUE, all.files = TRUE))
invisible(run(fc, fd, fm))
check("no disk writes", identical(before,
                                  sort(list.files(work, recursive = TRUE, all.files = TRUE))))

setwd(old)
unlink(work, recursive = TRUE)
if (n_fail > 0L) {
  cat(n_fail, "test(s) failed\n"); quit(save = "no", status = 1L)
}
cat("all tests passed\n")

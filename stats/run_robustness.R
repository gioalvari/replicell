# Robustness adapter: sensitivity analyses and secondary per-gene tests.
#
# Usage:
#   Rscript --vanilla /abs/stats/run_robustness.R counts.tsv donors.tsv \
#     mapping.tsv centers.tsv staging_dir
#
# Validates the prepared (Python-verified) inputs strictly, calls
# run_sensitivities() and run_secondary() unchanged, and writes
# sensitivities.tsv and secondary.tsv into staging_dir (never overwriting).
# Prints nothing to stdout; errors go to stderr without donor or gene data.

.N_GENES <- 26936L
.N_DONORS <- 34L
.ENSG_RE <- "^ENSG[0-9]{11}$"
.DONOR_COLUMNS <- c("pseudonym", "diagnosis", "age", "sex", "chemistry",
                    "bmi_ev1", "bmi_h5ad", "n_cells")
.MAP_COLUMNS <- c("source_symbol", "direction", "stable_ensg",
                  "target_feature_name", "gencode_versions", "match_type",
                  "include_primary", "include_exact66")
.MATCH_FLAGS <- list(exact = c("1", "1"), hgnc_previous = c("1", "0"),
                     historical_gencode = c("1", "0"),
                     absent_target = c("0", "0"))
.SENS_COLUMNS <- c("analysis", "status", "n_nd", "n_t2d", "estimate", "se",
                   "df", "p_value", "ci_low", "ci_high", "conclusion")
.SENS_NAMED <- c("primary_check", "exact66", "bmi_ev1", "bmi_h5ad",
                 "common_centers", "up_only", "down_only")
.SEC_COLUMNS <- c("stable_ensg", "direction", "testable", "log2fc", "p_value",
                  "fdr")
.NUM_RE <- "^[0-9]+(\\.[0-9]+)?$"

fail <- function(msg) {
  stop(structure(class = c("adapter_error", "error", "condition"),
                 list(message = msg, call = NULL)))
}

script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f) != 1L) fail("cannot locate the script directory")
  dirname(normalizePath(f, mustWork = TRUE))
}

read_tsv_strict <- function(path, columns, label) {
  if (!file.exists(path) || dir.exists(path)) fail(paste0(label, ": file not found"))
  raw <- readBin(path, "raw", n = file.info(path)$size)
  if (any(raw == as.raw(13L))) fail(paste0(label, ": CR line endings"))
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  if (length(lines) < 2L || any(!nzchar(lines))) fail(paste0(label, ": bad lines"))
  n_fields <- lengths(regmatches(lines, gregexpr("\t", lines, fixed = TRUE))) + 1L
  parts <- strsplit(lines, "\t", fixed = TRUE)
  header <- parts[[1L]]
  if (!is.null(columns) && !identical(header, columns)) fail(paste0(label, ": unexpected header"))
  if (any(n_fields != length(header))) fail(paste0(label, ": wrong number of fields"))
  body <- lapply(parts[-1L], function(p) c(p, rep("", length(header) - length(p))))
  m <- matrix(unlist(body, use.names = FALSE), ncol = length(header), byrow = TRUE)
  if (any(m != trimws(m))) fail(paste0(label, ": surrounding whitespace"))
  colnames(m) <- header
  m
}

read_counts <- function(path) {
  m <- read_tsv_strict(path, NULL, "counts")
  donors <- colnames(m)[-1L]
  if (colnames(m)[1L] != "stable_ensg") fail("counts: unexpected header")
  if (length(donors) != .N_DONORS || any(!nzchar(donors)) || anyDuplicated(donors)) {
    fail("counts: donor columns invalid")
  }
  genes <- m[, 1L]
  if (length(genes) != .N_GENES || !all(grepl(.ENSG_RE, genes)) || anyDuplicated(genes)) {
    fail("counts: gene IDs invalid")
  }
  v <- m[, -1L, drop = FALSE]
  if (!all(grepl("^[0-9]+$", v))) fail("counts: values are not nonnegative integers")
  x <- matrix(as.numeric(v), nrow = nrow(v), dimnames = list(genes, donors))
  if (any(!is.finite(x)) || any(x > 2^53)) fail("counts: values out of range")
  x
}

opt_num <- function(v, label) {
  if (!all(grepl(.NUM_RE, v))) fail(paste0("donors: invalid ", label))
  as.numeric(v)
}

read_donors <- function(path, centers_path) {
  m <- read_tsv_strict(path, .DONOR_COLUMNS, "donors")
  if (nrow(m) != .N_DONORS) fail("donors: unexpected number of donors")
  pid <- m[, "pseudonym"]
  if (any(!nzchar(pid)) || anyDuplicated(pid)) fail("donors: pseudonyms empty or duplicated")
  dx <- m[, "diagnosis"]
  if (!all(dx %in% c("ND", "T2D")) || sum(dx == "ND") != 17L) {
    fail("donors: expected 17 ND and 17 T2D")
  }
  if (!all(m[, "sex"] %in% c("female", "male"))) fail("donors: invalid sex")
  if (!all(m[, "chemistry"] %in% c("v2", "v3"))) fail("donors: invalid chemistry")
  if (!all(grepl(.NUM_RE, m[, "age"]))) fail("donors: invalid age")
  if (!all(grepl("^[1-9][0-9]*$", m[, "n_cells"]))) fail("donors: invalid n_cells")
  cm <- read_tsv_strict(centers_path, c("pseudonym", "common_center"), "centers")
  if (nrow(cm) != .N_DONORS || anyDuplicated(cm[, 1L]) || !setequal(cm[, 1L], pid)) {
    fail("centers: pseudonyms differ from donors")
  }
  if (!all(cm[, 2L] %in% c("0", "1"))) fail("centers: invalid common_center")
  data.frame(pseudonym = pid, diagnosis = dx, age = as.numeric(m[, "age"]),
             sex = m[, "sex"], chemistry = m[, "chemistry"],
             bmi_ev1 = opt_num(m[, "bmi_ev1"], "bmi_ev1"),
             bmi_h5ad = opt_num(m[, "bmi_h5ad"], "bmi_h5ad"),
             n_cells = as.numeric(m[, "n_cells"]),
             common_center = cm[match(pid, cm[, 1L]), 2L] == "1",
             stringsAsFactors = FALSE)
}

read_mapping <- function(path, gene_ids) {
  m <- read_tsv_strict(path, .MAP_COLUMNS, "mapping")
  dir <- m[, "direction"]; ensg <- m[, "stable_ensg"]; mt <- m[, "match_type"]
  if (any(!nzchar(m[, "source_symbol"])) || anyDuplicated(m[, "source_symbol"])) {
    fail("mapping: symbols empty or duplicated")
  }
  if (!all(dir %in% c("up", "down"))) fail("mapping: invalid direction")
  if (!all(grepl(.ENSG_RE, ensg)) || anyDuplicated(ensg)) fail("mapping: stable_ensg invalid")
  if (!all(mt %in% names(.MATCH_FLAGS))) fail("mapping: invalid match_type")
  flags <- do.call(rbind, .MATCH_FLAGS[mt])
  if (any(m[, "include_primary"] != flags[, 1L]) ||
      any(m[, "include_exact66"] != flags[, 2L])) {
    fail("mapping: flags inconsistent with match_type")
  }
  if (any((mt == "absent_target") != (m[, "target_feature_name"] == ""))) {
    fail("mapping: target_feature_name inconsistent")
  }
  prim <- m[, "include_primary"] == "1"; ex <- m[, "include_exact66"] == "1"
  if (nrow(m) != 79L || sum(dir == "up") != 59L ||
      sum(prim & dir == "up") != 58L || sum(prim & dir == "down") != 20L ||
      sum(ex) != 66L) {
    fail("mapping: unexpected gene counts")
  }
  if (!all(ensg[prim] %in% gene_ids)) fail("mapping: primary gene missing from counts")
  as.data.frame(m, stringsAsFactors = FALSE)
}

num <- function(x) ifelse(is.na(x), "NA", sprintf("%.15g", x))

check_sens <- function(s) {
  if (!is.data.frame(s) || !identical(names(s), .SENS_COLUMNS)) fail("sensitivities: bad shape")
  a <- as.character(s$analysis)
  if (nrow(s) != 41L || !identical(sort(a[a != "loo"]), sort(.SENS_NAMED)) ||
      sum(a == "loo") != .N_DONORS) {
    fail("sensitivities: unexpected analyses")
  }
  if (!all(s$status %in% c("ok", "unavailable"))) fail("sensitivities: bad status")
  loo <- s$estimate[a == "loo"]
  if (is.unsorted(loo[!is.na(loo)])) fail("sensitivities: loo not sorted")
  ok <- s$status == "ok"
  if (anyNA(s$estimate[ok])) fail("sensitivities: missing estimate")
  if (!all(is.na(s$conclusion) |
           s$conclusion %in% c("supported", "opposite", "inconclusive"))) {
    fail("sensitivities: bad conclusion")
  }
  data.frame(analysis = a, status = s$status,
             n_nd = num(s$n_nd), n_t2d = num(s$n_t2d),
             estimate = num(s$estimate), se = num(s$se), df = num(s$df),
             p_value = num(s$p_value), ci_low = num(s$ci_low),
             ci_high = num(s$ci_high),
             conclusion = ifelse(is.na(s$conclusion), "NA", s$conclusion),
             stringsAsFactors = FALSE)
}

check_sec <- function(s, mapping) {
  if (!is.data.frame(s) || !identical(names(s), .SEC_COLUMNS)) fail("secondary: bad shape")
  if (!is.logical(s$testable) || anyNA(s$testable)) fail("secondary: bad testable")
  if (anyDuplicated(s$stable_ensg) || !all(s$stable_ensg %in% mapping$stable_ensg) ||
      !all(s$direction %in% c("up", "down"))) {
    fail("secondary: unexpected genes")
  }
  if (any(!is.na(s$log2fc[!s$testable]))) fail("secondary: untestable gene has log2fc")
  data.frame(stable_ensg = s$stable_ensg, direction = s$direction,
             testable = ifelse(s$testable, "TRUE", "FALSE"),
             log2fc = num(s$log2fc), p_value = num(s$p_value), fdr = num(s$fdr),
             stringsAsFactors = FALSE)
}

write_out <- function(df, path) {
  tmp <- tempfile(".partial-", tmpdir = dirname(path))
  lines <- c(paste(names(df), collapse = "\t"),
             do.call(paste, c(unname(as.list(df)), sep = "\t")))
  writeLines(lines, tmp, sep = "\n", useBytes = TRUE)
  if (file.exists(path) || !file.rename(tmp, path)) {
    unlink(tmp); fail("output exists or cannot be written")
  }
}

main <- function(args) {
  if (length(args) != 5L) {
    fail("usage: run_robustness.R counts donors mapping centers staging_dir")
  }
  staging <- args[[5L]]
  if (!dir.exists(staging)) fail("staging directory not found")
  outs <- file.path(staging, c("sensitivities.tsv", "secondary.tsv"))
  if (any(file.exists(outs))) fail("refusing to overwrite existing outputs")
  here <- script_dir()
  env <- new.env(parent = globalenv())
  for (f in c("score.R", "model.R", "sensitivity.R", "secondary.R")) {
    sys.source(file.path(here, "R", f), envir = env)
  }
  counts <- read_counts(args[[1L]])
  donors <- read_donors(args[[2L]], args[[4L]])
  mapping <- read_mapping(args[[3L]], rownames(counts))
  if (!setequal(colnames(counts), donors$pseudonym)) {
    fail("donor pseudonyms differ between counts and donors")
  }
  donors <- donors[match(colnames(counts), donors$pseudonym), , drop = FALSE]
  rownames(donors) <- NULL

  sens <- tryCatch(env$run_sensitivities(counts, donors, mapping),
                   error = function(e) fail("sensitivity analysis failed"))
  sec <- tryCatch(env$run_secondary(counts, donors, mapping),
                  error = function(e) fail("secondary analysis failed"))
  sens <- check_sens(sens)
  sec <- check_sec(sec, mapping)
  write_out(sens, outs[1L])
  write_out(sec, outs[2L])
}

status <- tryCatch({
  main(commandArgs(trailingOnly = TRUE))
  0L
}, adapter_error = function(e) {
  message("run_robustness: ", conditionMessage(e))
  1L
}, error = function(e) {
  message("run_robustness: unexpected error")
  1L
})
quit(save = "no", status = status)

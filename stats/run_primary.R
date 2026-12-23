# Primary analysis adapter (STUDY_PROTOCOL.md sections 4-7).
#
# Usage:
#   Rscript --vanilla /abs/path/stats/run_primary.R counts.tsv donors.tsv mapping.tsv
#
# Reads the prepared counts and donor tables and the frozen feature mapping,
# validates them strictly, then runs signature_score() and fit_signature()
# unchanged. Writes only to stdout (one header and one data row) and stderr
# (a short error message without donor or gene data). Writes no files.

.EXPECTED_GENES <- 26936L
.EXPECTED_DONORS <- 34L
.EXPECTED_CELLS <- 63350
.DONOR_COLUMNS <- c("pseudonym", "diagnosis", "age", "sex", "chemistry",
                    "bmi_ev1", "bmi_h5ad", "n_cells")
.MAP_COLUMNS <- c("source_symbol", "direction", "stable_ensg",
                  "target_feature_name", "gencode_versions", "match_type",
                  "include_primary", "include_exact66")
.MATCH_FLAGS <- list(exact = c("1", "1"), hgnc_previous = c("1", "0"),
                     historical_gencode = c("1", "0"),
                     absent_target = c("0", "0"))
.VERSIONS <- c("v28", "v32", "v38")
.ENSG_RE <- "^ENSG[0-9]{11}$"
.OUT_COLUMNS <- c("estimate", "se", "df", "p_value", "ci_low", "ci_high",
                  "conclusion")

fail <- function(msg) {
  stop(structure(class = c("adapter_error", "error", "condition"),
                 list(message = msg, call = NULL)))
}

script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (length(f) != 1L) fail("cannot locate the script directory")
  dirname(normalizePath(f, mustWork = TRUE))
}

# Read a tab-separated file as a character matrix; every value is kept as
# text, no quoting, comments or type conversion.
read_tsv_strict <- function(path, columns, label) {
  if (!file.exists(path) || dir.exists(path)) fail(paste0(label, ": file not found"))
  raw <- readBin(path, "raw", n = file.info(path)$size)
  if (any(raw == as.raw(13L))) fail(paste0(label, ": CR line endings"))
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  if (length(lines) < 2L) fail(paste0(label, ": no data rows"))
  if (any(!nzchar(lines))) fail(paste0(label, ": empty line"))
  parts <- strsplit(lines, "\t", fixed = TRUE)
  # strsplit drops a trailing empty field; count tabs instead.
  n_fields <- lengths(regmatches(lines, gregexpr("\t", lines, fixed = TRUE))) + 1L
  header <- parts[[1L]]
  if (!is.null(columns) && !identical(header, columns)) {
    fail(paste0(label, ": unexpected header"))
  }
  if (any(n_fields != length(header))) fail(paste0(label, ": wrong number of fields"))
  body <- lapply(parts[-1L], function(p) c(p, rep("", length(header) - length(p))))
  m <- matrix(unlist(body, use.names = FALSE), ncol = length(header), byrow = TRUE)
  if (any(m != trimws(m))) fail(paste0(label, ": surrounding whitespace"))
  colnames(m) <- header
  m
}

read_counts <- function(path) {
  m <- read_tsv_strict(path, NULL, "counts")
  header <- colnames(m)
  if (header[1L] != "stable_ensg") fail("counts: unexpected header")
  donors <- header[-1L]
  if (length(donors) != .EXPECTED_DONORS) fail("counts: unexpected number of donors")
  if (any(!nzchar(donors)) || anyDuplicated(donors)) {
    fail("counts: donor columns empty or duplicated")
  }
  genes <- m[, 1L]
  if (length(genes) != .EXPECTED_GENES) fail("counts: unexpected number of genes")
  if (!all(grepl(.ENSG_RE, genes)) || anyDuplicated(genes)) {
    fail("counts: gene IDs are not unique stable ENSG IDs")
  }
  v <- m[, -1L, drop = FALSE]
  if (!all(grepl("^[0-9]+$", v))) fail("counts: values are not nonnegative integers")
  x <- matrix(as.numeric(v), nrow = nrow(v), dimnames = list(genes, donors))
  if (any(!is.finite(x)) || any(x > 2^53)) fail("counts: values out of range")
  x
}

read_donors <- function(path) {
  m <- read_tsv_strict(path, .DONOR_COLUMNS, "donors")
  if (nrow(m) != .EXPECTED_DONORS) fail("donors: unexpected number of donors")
  pid <- m[, "pseudonym"]
  if (any(!nzchar(pid)) || anyDuplicated(pid)) fail("donors: pseudonyms empty or duplicated")
  dx <- m[, "diagnosis"]
  if (!all(dx %in% c("ND", "T2D"))) fail("donors: invalid diagnosis")
  if (sum(dx == "ND") != 17L || sum(dx == "T2D") != 17L) {
    fail("donors: expected 17 ND and 17 T2D")
  }
  if (!all(m[, "sex"] %in% c("female", "male"))) fail("donors: invalid sex")
  if (!all(m[, "chemistry"] %in% c("v2", "v3"))) fail("donors: invalid chemistry")
  age_txt <- m[, "age"]
  if (!all(grepl("^[0-9]+(\\.[0-9]+)?$", age_txt))) fail("donors: invalid age")
  cells_txt <- m[, "n_cells"]
  if (!all(grepl("^[1-9][0-9]*$", cells_txt))) fail("donors: invalid n_cells")
  cells <- as.numeric(cells_txt)
  if (sum(cells) != .EXPECTED_CELLS) fail("donors: n_cells total is not as expected")
  data.frame(pseudonym = pid, diagnosis = dx, age = as.numeric(age_txt),
             sex = m[, "sex"], chemistry = m[, "chemistry"],
             stringsAsFactors = FALSE)
}

read_mapping <- function(path, gene_ids) {
  m <- read_tsv_strict(path, .MAP_COLUMNS, "mapping")
  sym <- m[, "source_symbol"]
  dir <- m[, "direction"]
  ensg <- m[, "stable_ensg"]
  mt <- m[, "match_type"]
  if (any(!nzchar(sym)) || anyDuplicated(sym)) fail("mapping: symbols empty or duplicated")
  if (!all(dir %in% c("up", "down"))) fail("mapping: invalid direction")
  if (!all(grepl(.ENSG_RE, ensg)) || anyDuplicated(ensg)) {
    fail("mapping: stable_ensg invalid or duplicated")
  }
  if (!all(mt %in% names(.MATCH_FLAGS))) fail("mapping: invalid match_type")
  flags <- do.call(rbind, .MATCH_FLAGS[mt])
  if (any(m[, "include_primary"] != flags[, 1L]) ||
      any(m[, "include_exact66"] != flags[, 2L])) {
    fail("mapping: flags inconsistent with match_type")
  }
  vers_ok <- vapply(strsplit(m[, "gencode_versions"], ";", fixed = TRUE),
                    function(v) length(v) > 0L && all(v %in% .VERSIONS) &&
                      !anyDuplicated(v), logical(1))
  if (!all(vers_ok)) fail("mapping: invalid gencode_versions")
  if (any((mt == "absent_target") != (m[, "target_feature_name"] == ""))) {
    fail("mapping: target_feature_name inconsistent")
  }
  if (length(sym) != 79L || sum(dir == "up") != 59L || sum(dir == "down") != 20L) {
    fail("mapping: source counts are not 79/59/20")
  }
  prim <- m[, "include_primary"] == "1"
  up <- ensg[prim & dir == "up"]
  down <- ensg[prim & dir == "down"]
  if (length(up) != 58L || length(down) != 20L) {
    fail("mapping: primary counts are not 78/58/20")
  }
  if (!all(c(up, down) %in% gene_ids)) fail("mapping: primary gene missing from counts")
  list(up = up, down = down)
}

format_row <- function(res) {
  num <- function(x) sprintf("%.17g", x)
  if (!res$conclusion %in% c("supported", "opposite", "inconclusive")) {
    fail("unexpected conclusion")
  }
  c(num(res$estimate), num(res$se), sprintf("%d", as.integer(res$df)),
    num(res$p_value), num(res$ci_low), num(res$ci_high), res$conclusion)
}

main <- function(args) {
  if (length(args) != 3L) fail("usage: run_primary.R counts.tsv donors.tsv mapping.tsv")
  here <- script_dir()
  env <- new.env(parent = globalenv())
  sys.source(file.path(here, "R", "score.R"), envir = env)
  sys.source(file.path(here, "R", "model.R"), envir = env)

  counts <- read_counts(args[[1L]])
  donors <- read_donors(args[[2L]])
  sig <- read_mapping(args[[3L]], rownames(counts))
  if (!setequal(colnames(counts), donors$pseudonym)) {
    fail("donor pseudonyms differ between counts and donors")
  }
  donors <- donors[match(colnames(counts), donors$pseudonym), , drop = FALSE]

  res <- tryCatch({
    scores <- env$signature_score(counts, sig$up, sig$down)
    env$fit_signature(scores, donors)
  }, error = function(e) fail("analysis failed"))

  cat(paste(.OUT_COLUMNS, collapse = "\t"), "\n", sep = "")
  cat(paste(format_row(res), collapse = "\t"), "\n", sep = "")
}

status <- tryCatch({
  main(commandArgs(trailingOnly = TRUE))
  0L
}, adapter_error = function(e) {
  message("run_primary: ", conditionMessage(e))
  1L
}, error = function(e) {
  message("run_primary: unexpected error")
  1L
})
quit(save = "no", status = status)

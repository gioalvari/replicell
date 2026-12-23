# Exploratory, one-factor-at-a-time sensitivity bridge for five discordant
# genes (FTSJ3, RINT1, COASY, SLC35A2, SLC31A1) between the Bandesh et al.
# beta-cell T2D vs ND edgeR analysis and the Replicell secondary QL endpoint
# (STUDY_PROTOCOL.md sections 9-10; FIG2A_PLAN.md item 3).
#
# Ordered bridge, not a causal decomposition and not model selection: each
# stage changes one setting relative to the preceding stage (stage h5_bmih5
# necessarily changes counts and metadata together). Nothing is tuned.
#
# edgeR 4.10.7 functions (installed reference manual, help pages DGEList,
# calcNormFactors/normLibSizes, filterByExpr, estimateDisp, glmFit, glmLRT,
# glmQLFit, glmQLFTest; https://bioconductor.org/packages/release/bioc/
# manuals/edgeR/man/edgeR.pdf). Author model transcribed in
# stats/bandesh_refit.R (Zenodo 10.5281/zenodo.14656366, CC BY 4.0).
#
# Usage:
#   Rscript --vanilla stats/decompose.R DATA_ROOT MAPPING.tsv NEWDIR
# DATA_ROOT is the private replicell-data directory. NEWDIR must not exist.

.DC_GENES <- c(FTSJ3 = "ENSG00000108592", RINT1 = "ENSG00000135249",
               COASY = "ENSG00000068120", SLC35A2 = "ENSG00000102100",
               SLC31A1 = "ENSG00000136868")
.DC_SHA <- c(
  "bandesh-zenodo/extracted/BetaPseudobulk.rds" =
    "ea16aa84ac8bdd8c38f650aa640db95702031b8b48f9b0cdfeba62529420f923",
  "bandesh-fig2a-v1/fit-3.34.1/refit.tsv" =
    "22d6e51c0517707257fca8fdb874d59c82494d9e12540424f87ab1efb90cb703",
  "bandesh-fig2a-v1/fit-4.2.2/refit.tsv" =
    "5c417ede83bd3a9de08c4d8d102ac7cd5f8abc732395e7e44c44c100fe970e72",
  "bandesh-fig2a-v1/fit-4.10.7/refit.tsv" =
    "9ece54a07707491c98d7d15909e781ac5ea35ea2f91aa3e3e92621ac190df650",
  "bandesh-inputs-v1/counts.tsv" =
    "0dfc93851a691af53a9be94b3d388ff580eb0269072635ffc5dcfe26bd3244c8",
  "bandesh-inputs-v1/donors.tsv" =
    "92e72118f80224ae188628faef9dbc53e67118a6e0d5fdd6521d677f5460fefe",
  "prepare-v1/counts.tsv" =
    "9f3ff37d37f8da292efb94f66089496cbf44e39f03f863234b73114bb572b865",
  "robustness-v1/secondary.tsv" =
    "fd796ec51fc9075116303e5afde4d1e3e86757d8706870ac5f68ad8798beddf5")
.DC_MAP_SHA <- "e4736c91412e06f557da7e759b12cb303b120ceb5b7e5ac89cbd0f6288b35ef3"
.DC_EDGER <- "4.10.7"
.DC_COLS <- c("stage", "gene", "log2fc", "p_value", "fdr_full", "fdr_78",
              "n_tested", "change")

.dc_stop <- function(msg) stop(paste0("decompose: ", msg), call. = FALSE)

dc_sha256 <- function(path) {
  out <- system2("/usr/bin/shasum", c("-a", "256", shQuote(path)), stdout = TRUE)
  h <- sub("\\s.*$", "", out[1])
  if (!grepl("^[0-9a-f]{64}$", h)) .dc_stop("hash failed")
  h
}

#' Fit one variant. counts: integer matrix genes x donors (ND/T2D only);
#' meta: data.frame aligned to columns with cond, chem (V2/V3), sex (F/M),
#' race (AA/H/W), bmi, age. Returns list(table = data.frame(gene, log2fc,
#' p_value, fdr_full), n_tested).
dc_fit <- function(counts, meta, covars = c("race", "bmi"),
                   lib = c("author", "full"), tmm = c("filtered", "all"),
                   filter = c("author", "fbe"), test = c("lrt", "ql")) {
  lib <- match.arg(lib); tmm <- match.arg(tmm)
  filter <- match.arg(filter); test <- match.arg(test)
  if (!is.matrix(counts) || !identical(colnames(counts), meta$id)) {
    .dc_stop("counts/meta not aligned")
  }
  if (!all(meta$cond %in% c("ND", "T2D"))) .dc_stop("only ND/T2D allowed")
  if (tmm == "all" && lib != "full") .dc_stop("tmm=all requires lib=full")
  # Author design ~0 + cond + chem + sex [+ race] [+ scaled BMI] + scaled age.
  f1 <- factor(meta$cond, levels = c("ND", "T2D"))
  f2 <- factor(meta$chem, levels = c("V2", "V3"))
  f3 <- factor(meta$sex, levels = c("F", "M"))
  f4 <- factor(meta$race, levels = c("AA", "H", "W"))
  f5 <- scale(as.numeric(meta$bmi), scale = TRUE)
  f7 <- scale(as.numeric(meta$age), scale = TRUE)
  X <- cbind(ND = as.numeric(f1 == "ND"), T2D = as.numeric(f1 == "T2D"),
             V3 = as.numeric(f2 == "V3"), Male = as.numeric(f3 == "M"))
  if ("race" %in% covars) {
    X <- cbind(X, Hispanic = as.numeric(f4 == "H"), White = as.numeric(f4 == "W"))
  }
  if ("bmi" %in% covars) X <- cbind(X, BMI = as.numeric(f5))
  X <- cbind(X, Age = as.numeric(f7))
  if (anyNA(X) || qr(X)$rank < ncol(X)) .dc_stop("design not full rank / NA")
  contrast <- c(-1, 1, rep(0, ncol(X) - 2))

  libsz <- colSums(counts)
  y <- edgeR::DGEList(counts = counts, lib.size = libsz)
  if (tmm == "all") {
    nz <- rowSums(counts) > 0
    nf <- edgeR::normLibSizes(counts[nz, , drop = FALSE], lib.size = libsz,
                              method = "TMM")
    y$samples$norm.factors <- as.numeric(nf)
  }
  if (filter == "author") {
    g1 <- f1 == "ND"; g2 <- f1 == "T2D"
    r1 <- rowSums(counts[, g1, drop = FALSE] > 0)
    r2 <- rowSums(counts[, g2, drop = FALSE] > 0)
    keep <- unique(c(which(r1 > 0.3 * sum(g1)), which(r2 > 0.3 * sum(g2))))
  } else {
    keep <- which(edgeR::filterByExpr(y, design = X))
  }
  y1 <- y[keep, , keep.lib.sizes = (lib == "full")]
  if (tmm == "filtered") y1 <- edgeR::normLibSizes(y1, method = "TMM")

  if (test == "lrt") {
    y1 <- edgeR::estimateDisp(y1, X)
    fit <- edgeR::glmFit(y1, X)
    tt <- edgeR::glmLRT(fit, contrast = contrast)$table
  } else {
    fit <- edgeR::glmQLFit(y1, X, legacy = FALSE, robust = FALSE)
    tt <- edgeR::glmQLFTest(fit, contrast = contrast)$table
  }
  chk <- (fit$coefficients[, "T2D"] - fit$coefficients[, "ND"]) / log(2)
  if (!isTRUE(all.equal(unname(tt$logFC), unname(chk), tolerance = 1e-6))) {
    .dc_stop("contrast sign check failed")
  }
  tab <- data.frame(gene = rownames(tt), log2fc = tt$logFC, p_value = tt$PValue,
                    fdr_full = stats::p.adjust(tt$PValue, "BH"),
                    stringsAsFactors = FALSE)
  list(table = tab, n_tested = nrow(tab))
}

#' BH over the fixed 78 IDs; untested members get p = 1.
dc_fdr78 <- function(tab, ids78) {
  if (length(ids78) != 78L || anyDuplicated(ids78)) .dc_stop("need 78 unique IDs")
  p <- tab$p_value[match(ids78, tab$gene)]
  p[is.na(p)] <- 1
  stats::setNames(stats::p.adjust(p, "BH"), ids78)
}

#' Rows for the five genes. key: "symbol" or "ensg". fdr78: named vector or NULL.
dc_rows <- function(stage, tab, n_tested, key, fdr78, change) {
  ids <- if (key == "symbol") names(.DC_GENES) else unname(.DC_GENES)
  i <- match(ids, tab$gene)
  data.frame(stage = stage, gene = names(.DC_GENES),
             log2fc = tab$log2fc[i], p_value = tab$p_value[i],
             fdr_full = if ("fdr_full" %in% names(tab)) tab$fdr_full[i] else NA_real_,
             fdr_78 = if (is.null(fdr78)) NA_real_ else unname(fdr78[ids]),
             n_tested = as.integer(n_tested), change = change,
             stringsAsFactors = FALSE)
}

dc_bridge <- function(rows) {
  b <- do.call(rbind, rows)
  rownames(b) <- NULL
  if (!identical(names(b), .DC_COLS)) .dc_stop("bridge columns")
  st <- unique(b$stage)
  if (!all(table(b$stage)[st] == 5L)) .dc_stop("each stage needs 5 rows")
  b
}

.dc_read_tsv <- function(path) {
  utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE,
                    quote = "", comment.char = "", na.strings = "NA")
}

#' Convert bandesh-inputs donors to the author Design format (key: pseudonym).
dc_author_design <- function(donors, bmi_col) {
  mp <- function(x, from, to) {
    if (!all(x %in% from)) .dc_stop("unexpected donor value")
    to[match(x, from)]
  }
  data.frame(
    Chemistry = mp(donors$chemistry, c("v2", "v3"), c("V2", "V3")),
    Condition = donors$diagnosis,
    Sex = mp(donors$sex, c("female", "male"), c("F", "M")),
    BMI = as.numeric(donors[[bmi_col]]),
    Race = mp(donors$ancestry, c("AA", "H", "E"), c("AA", "H", "W")),
    HbA1c = NA_real_, Age = as.numeric(donors$age), Ncells = donors$n_cells,
    row.names = donors$pseudonym, stringsAsFactors = FALSE)
}

dc_meta <- function(design) {
  data.frame(id = rownames(design), cond = design$Condition,
             chem = design$Chemistry, sex = design$Sex, race = design$Race,
             bmi = design$BMI, age = design$Age, stringsAsFactors = FALSE)
}

dc_main <- function(args) {
  t0 <- Sys.time()
  if (length(args) != 3L) .dc_stop("usage: decompose.R DATA_ROOT MAPPING NEWDIR")
  root <- args[1]; map_path <- args[2]; outdir <- args[3]
  if (file.exists(outdir)) .dc_stop("output directory exists; refusing to overwrite")
  ver <- as.character(utils::packageVersion("edgeR"))
  if (!identical(ver, .DC_EDGER)) .dc_stop("edgeR version mismatch")
  paths <- file.path(root, names(.DC_SHA))
  got <- vapply(paths, dc_sha256, "")
  if (!identical(unname(got), unname(.DC_SHA))) .dc_stop("input hash mismatch")
  if (!identical(dc_sha256(map_path), .DC_MAP_SHA)) .dc_stop("mapping hash mismatch")
  here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",
    commandArgs(FALSE), value = TRUE)), mustWork = TRUE))
  sys.source(file.path(here, "bandesh_refit.R"), envir = environment())

  mapping <- .dc_read_tsv(map_path)
  m78 <- mapping[mapping$include_primary == 1, ]
  ids78 <- m78$stable_ensg
  if (length(ids78) != 78L) .dc_stop("mapping: expected 78 primary")
  mm <- m78[match(.DC_GENES, m78$stable_ensg), ]
  if (anyNA(mm$stable_ensg) || !all(mm$match_type == "exact") ||
      !identical(mm$source_symbol, names(.DC_GENES))) {
    .dc_stop("five genes not exact unambiguous mapping matches")
  }

  rows <- list(); summ <- list(); checks <- character()
  add_sum <- function(stage, tab, n) {
    summ[[length(summ) + 1L]] <<- data.frame(stage = stage, n_tested = n,
      n_fdr05 = sum(tab$fdr_full < 0.05),
      n_sel = sum(tab$fdr_full <= 0.05 & abs(tab$log2fc) >= 0.585),
      n_sel_up = sum(tab$fdr_full <= 0.05 & tab$log2fc >= 0.585),
      n_sel_down = sum(tab$fdr_full <= 0.05 & tab$log2fc <= -0.585))
  }

  # Version controls from archived refits (Zenodo pseudobulk, author model).
  for (v in c("3.34.1", "4.2.2")) {
    r <- .dc_read_tsv(file.path(root, sprintf("bandesh-fig2a-v1/fit-%s/refit.tsv", v)))
    tab <- data.frame(gene = r$gene, log2fc = r$log2fc, p_value = r$p_value,
                      fdr_full = r$fdr)
    st <- paste0("z_e", v)
    rows[[st]] <- dc_rows(st, tab, nrow(r), "symbol", NULL,
      if (v == "3.34.1") "archived author refit, edgeR 3.34.1 (published version)"
      else "archived author refit, edgeR 4.2.2 (authors' sessionInfo)")
    add_sum(st, tab, nrow(r))
  }
  # Author model, edgeR 4.10.7, live on Zenodo RDS; anchor fit-4.10.7.
  zd <- br_validate(readRDS(paths[1]))
  zr <- br_edger_fun(zd)
  ztab <- data.frame(gene = rownames(zr$table), log2fc = zr$table$logFC,
                     p_value = zr$table$PValue, fdr_full = zr$table$FDR)
  a <- .dc_read_tsv(file.path(root, "bandesh-fig2a-v1/fit-4.10.7/refit.tsv"))
  i <- match(a$gene, ztab$gene)
  d1 <- max(abs(c(a$log2fc - ztab$log2fc[i], a$p_value - ztab$p_value[i],
                  a$fdr - ztab$fdr_full[i])))
  if (anyNA(i) || !(d1 < 1e-9)) .dc_stop("live Zenodo fit does not match fit-4.10.7")
  checks <- c(checks, sprintf("z_e4.10.7 vs archived fit-4.10.7: %d genes, max abs diff %.2e", nrow(a), d1))
  rows$z <- dc_rows("z_e4.10.7", ztab, zr$n_keep, "symbol", NULL,
                    "same model and data, edgeR 4.10.7")
  add_sum("z_e4.10.7", ztab, zr$n_keep)

  # H5AD counts + EV1 metadata (pseudonym key only).
  cn <- .dc_read_tsv(file.path(root, "bandesh-inputs-v1/counts.tsv"))
  cm <- as.matrix(cn[, -1]); rownames(cm) <- cn$stable_ensg
  storage.mode(cm) <- "double"
  dn <- .dc_read_tsv(file.path(root, "bandesh-inputs-v1/donors.tsv"))
  if (!identical(colnames(cm), dn$pseudonym)) .dc_stop("counts/donors key mismatch")
  pc <- .dc_read_tsv(file.path(root, "prepare-v1/counts.tsv"))
  pm <- as.matrix(pc[, -1]); rownames(pm) <- pc$stable_ensg
  if (!identical(rownames(pm), rownames(cm)) ||
      !all(pm == cm[, colnames(pm)])) .dc_stop("H5AD counts differ from prepared counts")
  checks <- c(checks, "bandesh-inputs 34 ND/T2D columns identical to prepare-v1 counts")

  author_h5 <- function(bmi_col) {
    des <- dc_author_design(dn, bmi_col)
    r <- br_edger_fun(br_validate(list(Counts = as.data.frame(cm), Design = des)))
    list(tab = data.frame(gene = rownames(r$table), log2fc = r$table$logFC,
                          p_value = r$table$PValue, fdr_full = r$table$FDR,
                          stringsAsFactors = FALSE), n = r$n_keep, des = des)
  }
  s <- author_h5("bmi_h5ad")
  rows$h1 <- dc_rows("h5_bmih5", s$tab, s$n, "ensg", dc_fdr78(s$tab, ids78),
    "H5AD counts + EV1 metadata (BMI from H5AD), author model")
  add_sum("h5_bmih5", s$tab, s$n)
  s <- author_h5("bmi_ev1")
  rows$h2 <- dc_rows("h5_bmiev1", s$tab, s$n, "ensg", dc_fdr78(s$tab, ids78),
    "BMI from EV1 instead of H5AD")
  add_sum("h5_bmiev1", s$tab, s$n)

  des <- s$des[s$des$Condition %in% c("ND", "T2D"), ]
  meta <- dc_meta(des)
  c34 <- cm[, meta$id]
  # Self-check: dc_fit with author settings reproduces br_edger_fun.
  self <- dc_fit(c34, meta)
  j <- match(s$tab$gene, self$table$gene)
  d2 <- max(abs(c(s$tab$log2fc - self$table$log2fc[j],
                  s$tab$p_value - self$table$p_value[j])))
  if (anyNA(j) || !(d2 < 1e-8)) .dc_stop("dc_fit author settings disagree with br_edger_fun")
  checks <- c(checks, sprintf("dc_fit(author) vs br_edger_fun on h5_bmiev1: max abs diff %.2e", d2))

  stages <- list(
    list("no_bmi_anc", list(covars = character()),
         "drop BMI and ancestry jointly (age, sex, chemistry kept)"),
    list("lib_full", list(covars = character(), lib = "full"),
         "keep full library sizes after filtering (TMM still on filtered genes)"),
    list("tmm_all", list(covars = character(), lib = "full", tmm = "all"),
         "TMM on all nonzero genes before filtering (Replicell recipe)"),
    list("fbe", list(covars = character(), lib = "full", tmm = "all", filter = "fbe"),
         "filterByExpr(design) on TMM-normalised libraries replaces >30% rule"),
    list("ql", list(covars = character(), lib = "full", tmm = "all", filter = "fbe",
                    test = "ql"),
         "QL F-test (glmQLFit legacy=FALSE) replaces LRT"))
  last <- NULL
  for (st in stages) {
    r <- do.call(dc_fit, c(list(counts = c34, meta = meta), st[[2]]))
    f78 <- dc_fdr78(r$table, ids78)
    rows[[st[[1]]]] <- dc_rows(st[[1]], r$table, r$n_tested, "ensg", f78, st[[3]])
    add_sum(st[[1]], r$table, r$n_tested)
    last <- list(r = r, f78 = f78)
  }

  # Anchor: Replicell secondary endpoint (BH over 78 only).
  sec <- .dc_read_tsv(file.path(root, "robustness-v1/secondary.tsv"))
  if (!setequal(sec$stable_ensg, ids78)) .dc_stop("secondary IDs differ from mapping")
  k <- match(sec$stable_ensg, last$r$table$gene)
  if (anyNA(k) || !all(sec$testable)) .dc_stop("secondary genes not all tested in ql stage")
  d3 <- max(abs(c(sec$log2fc - last$r$table$log2fc[k], sec$p_value - last$r$table$p_value[k],
                  sec$fdr - last$f78[sec$stable_ensg])))
  if (!(d3 < 1e-6)) .dc_stop(sprintf("ql stage does not reproduce secondary.tsv (%.2e)", d3))
  checks <- c(checks, sprintf("ql stage vs robustness-v1/secondary.tsv (78 genes: log2fc, p, fdr_78): max abs diff %.2e; n_tested %d", d3, last$r$n_tested))
  stab <- data.frame(gene = sec$stable_ensg, log2fc = sec$log2fc, p_value = sec$p_value)
  rows$rep <- dc_rows("replicell", stab, last$r$n_tested, "ensg",
    stats::setNames(sec$fdr, sec$stable_ensg),
    "archived Replicell endpoint: same fit, BH over 78 only")

  bridge <- dc_bridge(rows)
  summ <- do.call(rbind, summ)

  old <- Sys.umask("077"); on.exit(Sys.umask(old), add = TRUE)
  if (!dir.create(outdir, mode = "0700")) .dc_stop("cannot create output dir")
  wt <- function(df, f) utils::write.table(df, file.path(outdir, f), sep = "\t",
                                           quote = FALSE, row.names = FALSE, na = "NA")
  wt(bridge, "bridge.tsv")
  wt(summ, "stage_summary.tsv")
  man <- c("Replicell exploratory bridge for 5 discordant genes (not causal, no model selection)",
    paste("utc:", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
    paste("runtime_s:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)),
    paste("edgeR:", ver, "limma:", as.character(utils::packageVersion("limma"))),
    paste("script_sha256:", dc_sha256(file.path(here, "decompose.R"))),
    paste("bandesh_refit_sha256:", dc_sha256(file.path(here, "bandesh_refit.R"))),
    paste("mapping_sha256:", .DC_MAP_SHA),
    paste0("input_sha256 ", names(.DC_SHA), ": ", .DC_SHA),
    "fdr_78: BH over the 78 primary mapped ENSG (untested = p 1); NA for Zenodo symbol-keyed stages (membership of non-exact matches ambiguous)",
    "fdr_full: BH over all tested genes of that stage; n_tested = genes tested",
    "ancestry E (EV1) coded as W to match author Race levels; joins by pseudonym only",
    paste("check:", checks), "", "sessionInfo:",
    utils::capture.output(utils::sessionInfo()))
  writeLines(man, file.path(outdir, "manifest.txt"))
  sums <- vapply(file.path(outdir, c("bridge.tsv", "stage_summary.tsv", "manifest.txt")),
                 dc_sha256, "")
  writeLines(paste0(sums, "  ", basename(names(sums))), file.path(outdir, "SHA256SUMS"))
  invisible(bridge)
}

if (sys.nframe() == 0L) dc_main(commandArgs(trailingOnly = TRUE))

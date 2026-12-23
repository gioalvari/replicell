# Run from repo root: Rscript --vanilla stats/tests/test_decompose.R
# Synthetic data only.
source("stats/bandesh_refit.R")
source("stats/R/score.R"); source("stats/R/model.R"); source("stats/R/secondary.R")
source("stats/decompose.R")
suppressPackageStartupMessages(library(edgeR))

n_fail <- 0L
check <- function(name, ok) {
  if (isTRUE(ok)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}
err <- function(expr) {
  r <- try(expr, silent = TRUE)
  if (inherits(r, "try-error")) conditionMessage(attr(r, "condition")) else ""
}
near <- function(a, b, tol = 1e-8) isTRUE(all.equal(unname(a), unname(b), tolerance = tol))
absnear <- function(a, b, tol = 1e-8) length(a) == length(b) && !anyNA(a) && !anyNA(b) &&
  max(abs(a - b)) < tol

set.seed(11)
nd <- 34L; g <- 500L
ids <- sprintf("ENSG%011d", seq_len(g))
cond <- rep(c("ND", "T2D"), each = 17)
meta <- data.frame(id = sprintf("D%03d", seq_len(nd)), cond = cond,
  chem = rep(c("V2", "V3", "V3"), length.out = nd),
  sex = rep(c("F", "M"), 17), race = rep(c("AA", "H", "W", "W"), length.out = nd),
  bmi = round(runif(nd, 20, 40), 1), age = sample(30:70, nd, TRUE),
  stringsAsFactors = FALSE)
mu <- matrix(exp(runif(g, 1, 6)), g, nd)
mu[1:10, ] <- 200
mu[1:5, cond == "T2D"] <- mu[1:5, cond == "T2D"] * 4
mu[6:10, cond == "T2D"] <- mu[6:10, cond == "T2D"] / 4
cm <- matrix(rnbinom(g * nd, mu = mu, size = 15), g, nd,
             dimnames = list(ids, meta$id))
cm[11, ] <- 0
cm[12, ] <- 0; cm[12, which(cond == "T2D")[1:6]] <- 1   # author keeps, fbe drops
cm[13, ] <- 0; cm[13, which(cond == "ND")[1:3]] <- 20000   # filtered, large
storage.mode(cm) <- "double"

# 1. Author settings reproduce br_edger_fun.
des <- data.frame(Chemistry = meta$chem, Condition = meta$cond, Sex = meta$sex,
  BMI = meta$bmi, Race = meta$race, HbA1c = NA_real_, Age = meta$age,
  Ncells = 1L, row.names = meta$id, stringsAsFactors = FALSE)
br <- br_edger_fun(br_validate(list(Counts = as.data.frame(cm), Design = des)))
a <- dc_fit(cm, meta)
j <- match(rownames(br$table), a$table$gene)
check("author == br_edger_fun", !anyNA(j) && near(br$table$logFC, a$table$log2fc[j]) &&
  near(br$table$PValue, a$table$p_value[j]) && near(br$table$FDR, a$table$fdr_full[j]))
check("n_tested author", a$n_tested == br$n_keep)

# 2. Contrast sign.
r <- function(t, i) t$table[match(ids[i], t$table$gene), ]
check("sign up/down (LRT)", all(r(a, 1:5)$log2fc > 1) && all(r(a, 6:10)$log2fc < -1))
q <- dc_fit(cm, meta, character(), "full", "all", "fbe", "ql")
check("sign up/down (QL)", all(r(q, 1:5)$log2fc > 1) && all(r(q, 6:10)$log2fc < -1))

# 3. Filters.
check("author filter keeps 6/17 gene", ids[12] %in% a$table$gene && !ids[11] %in% a$table$gene)
check("fbe drops low gene", !ids[12] %in% q$table$gene)

# 4. Replicell endpoint: QL stage == run_secondary (78 synthetic mapped genes).
map <- data.frame(source_symbol = paste0("S", 1:78),
  direction = rep(c("up", "down"), 39), stable_ensg = ids[c(1:12, 101:166)],
  target_feature_name = paste0("S", 1:78), gencode_versions = "v38",
  match_type = "exact", include_primary = "1", include_exact66 = "1",
  stringsAsFactors = FALSE)
donors <- data.frame(pseudonym = meta$id, diagnosis = meta$cond, age = meta$age,
  sex = ifelse(meta$sex == "M", "male", "female"),
  chemistry = tolower(meta$chem), stringsAsFactors = FALSE)
sec <- run_secondary(cm, donors, map)
f78 <- dc_fdr78(q$table, map$stable_ensg)
k <- match(sec$stable_ensg[sec$testable], q$table$gene)
check("QL stage == run_secondary", absnear(sec$log2fc[sec$testable], q$table$log2fc[k], 1e-6) &&
  absnear(sec$p_value[sec$testable], q$table$p_value[k]) && absnear(sec$fdr, unname(f78)))
check("untestable in 78 counted as p=1", !sec$testable[sec$stable_ensg == ids[11]] &&
  near(f78, p.adjust(ifelse(is.na(q$table$p_value[match(map$stable_ensg, q$table$gene)]),
                            1, q$table$p_value[match(map$stable_ensg, q$table$gene)]), "BH")))

# 5. Covariate removal changes design width only; tmm/lib switches change results.
n0 <- dc_fit(cm, meta, character())
check("drop covars runs", n0$n_tested == a$n_tested)
lf <- dc_fit(cm, meta, character(), "full")
check("lib switch changes p", !ids[13] %in% lf$table$gene &&
  max(abs(lf$table$log2fc - n0$table$log2fc)) > 1e-3)
check("tmm=all needs full lib", grepl("requires", err(dc_fit(cm, meta, tmm = "all"))))

# 6. Guards.
m2 <- meta; m2$cond[1] <- "PD"
check("PD rejected", grepl("ND/T2D", err(dc_fit(cm, m2))))
m3 <- meta[rev(seq_len(nd)), ]
check("misalignment rejected", grepl("aligned", err(dc_fit(cm, m3))))
m4 <- meta; m4$race <- "W"
check("rank-deficient rejected", grepl("rank", err(dc_fit(cm, m4))))
check("fdr78 needs 78", grepl("78", err(dc_fdr78(q$table, ids[1:5]))))

# 7. Bridge rows and assembly.
.DC_GENES_SAVE <- .DC_GENES
.DC_GENES <- stats::setNames(ids[1:5], c("FTSJ3", "RINT1", "COASY", "SLC35A2", "SLC31A1"))
rw <- dc_rows("ql", q$table, q$n_tested, "ensg", f78, "x")
rz <- dc_rows("z", data.frame(gene = names(.DC_GENES), log2fc = 1:5, p_value = .1,
                             fdr_full = .2), 9, "symbol", NULL, "y")
b <- dc_bridge(list(rz, rw))
check("bridge columns", identical(names(b), .DC_COLS))
check("bridge order/labels", identical(b$gene, rep(names(.DC_GENES), 2)) &&
  identical(b$stage, rep(c("z", "ql"), each = 5)))
check("fdr_78 NA for symbol stage", all(is.na(b$fdr_78[1:5])) && !anyNA(b$fdr_78[6:10]))
check("bridge values", near(b$log2fc[6:10], r(q, 1:5)$log2fc) &&
  near(b$fdr_78[6:10], f78[ids[1:5]]))
check("fdr_full is full-family BH, not BH on 5", absnear(b$fdr_full[6:10], r(q, 1:5)$fdr_full, 1e-300) &&
  any(abs(b$fdr_full[6:10] - p.adjust(b$p_value[6:10], "BH")) > 0))
check("bad stage size", nzchar(err(dc_bridge(list(rz[1:4, ])))))
.DC_GENES <- .DC_GENES_SAVE

# 8. Donor mapping helper.
dn <- data.frame(pseudonym = c("A", "B"), diagnosis = c("ND", "T2D"), age = c(40, 50),
  sex = c("female", "male"), chemistry = c("v2", "v3"), bmi_ev1 = c(20, 30),
  bmi_h5ad = c(21, 31), n_cells = 1:2, ancestry = c("E", "AA"))
dd <- dc_author_design(dn, "bmi_h5ad")
check("author design mapping", identical(dd$Race, c("W", "AA")) &&
  identical(dd$Sex, c("F", "M")) && identical(dd$BMI, c(21, 31)))
dn$ancestry[1] <- "X"
check("unknown ancestry rejected", nzchar(err(dc_author_design(dn, "bmi_ev1"))))

# 9. CLI guard: existing output dir.
tmp <- tempfile("dct"); dir.create(tmp)
check("no overwrite", grepl("exists", err(dc_main(c(tmp, tmp, tmp)))))
unlink(tmp, recursive = TRUE)

cat(if (n_fail) sprintf("%d FAILED\n", n_fail) else "ALL PASSED\n")
quit(status = as.integer(n_fail > 0))

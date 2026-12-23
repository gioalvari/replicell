# Run from repo root: Rscript --vanilla stats/tests/test_adams_reference.R
# Synthetic data only.
source("stats/adams_reference.R")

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

tmp <- tempfile("adams_test_"); dir.create(tmp, mode = "0700")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

epi <- c("AT1", "AT2", "Basal", "Ciliated", "Club", "Goblet", "Mesothelial",
         "Neuroendocrine", "Ionocyte")
types7 <- c(sub("Neuroendocrine", "PNEC", epi), "Aberrant Basaloid", "Macrophage")
set.seed(7)
donors <- c(sprintf("X%03dI", 1:6), sprintf("X%03dC", 7:11), sprintf("X%03dCO", 12:13))
counts <- matrix(sample(5:60, length(types7) * length(donors), TRUE),
                 nrow = length(types7), dimnames = list(types7, donors))
counts["AT2", grepl("I$", donors)] <- c(1, 2, 3, 2, 1, 0)  # one IPF dropped
counts["AT2", grepl("C$", donors)] <- c(40, 50, 45, 60, 55)
exp_n <- c(donors = 13L, ipf = 6L, ctrl = 5L, copd = 2L)

write_s7 <- function(m, path) {
  df <- data.frame(cellType = rownames(m), m, check.names = FALSE)
  rownames(df) <- seq_len(nrow(df))
  utils::write.table(df, path, sep = "\t", quote = TRUE, col.names = NA)
}
write_s12 <- function(path, n_ipf, n_ctrl, fc, p, types = epi) {
  df <- data.frame(CellType = c(types, "Macrophage"), nIPF = n_ipf, nCtrl = n_ctrl,
    FoldChange = fc, Wilcoxon_pValue = p, Wilcoxon_pVal_fdr = p,
    Cell_Group = c(rep("Epithelial", length(types)), "Immune"))
  df[df$CellType != "AT2", c("FoldChange", "Wilcoxon_pValue")] <- 1
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

# Expected values by hand.
den <- colSums(counts[c(sub("Neuroendocrine", "PNEC", epi), "Aberrant Basaloid"), ])
fr <- counts["AT2", ] / den
x <- fr[grepl("I$", donors) & counts["AT2", ] > 0]; y <- fr[grepl("C$", donors)]
fc <- mean(x) / mean(y); p <- wilcox.test(x, y, exact = TRUE)$p.value

s7 <- file.path(tmp, "s7.txt"); s12 <- file.path(tmp, "s12.txt")
write_s7(counts, s7); write_s12(s12, 5, 5, round(fc, 9), signif(p, 3))
sha <- c(S7 = ar_sha256(s7), S12 = ar_sha256(s12))
out <- file.path(tmp, "out.tsv")

res <- ar_run(s7, s12, out, expected = sha, expect_n = exp_n)
check("positive counts", res$n_ipf == 5L && res$n_ctrl == 5L && res$n_copd_excluded == 2L)
check("positive fc", abs(res$fold_change - fc) < 1e-12)
check("positive p", abs(res$p_value - p) < 1e-15 && all(res$checks))
check("ten types incl PNEC", res$n_types == 10L && "PNEC" %in% res$types)
check("output mode 0600", format(file.mode(out)) == "600")
tab <- utils::read.delim(out, stringsAsFactors = FALSE)
check("no donor IDs in output", !any(sapply(donors, grepl, x = paste(tab$value, collapse = " "))))
check("refuse overwrite", grepl("output exists", err(ar_run(s7, s12, out, sha, exp_n))))

o2 <- function() file.path(tmp, paste0("o", sample.int(1e6, 1), ".tsv"))
check("hash mismatch", grepl("hash mismatch",
  err(ar_run(s7, s12, o2(), c(S7 = strrep("0", 64), S12 = sha[["S12"]]), exp_n))))
check("missing input", grepl("input missing", err(ar_run(file.path(tmp, "nope"), s12, o2()))))

bad <- counts; bad[1, 1] <- 1.5; b7 <- file.path(tmp, "b7.txt"); write_s7(bad, b7)
check("non-integer counts", grepl("non-negative integers", err(ar_read_s7(b7))))
bad <- counts; colnames(bad)[1] <- "X001Z"; b7 <- file.path(tmp, "b7b.txt"); write_s7(bad, b7)
check("bad donor suffix", grepl("suffix", err(ar_compute(ar_read_s7(b7), ar_read_s12(s12), exp_n))))
check("group sizes", grepl("group sizes", err(ar_compute(ar_read_s7(s7), ar_read_s12(s12), exp_n + 1L))))
b12 <- file.path(tmp, "b12.txt"); write_s12(b12, 5, 5, fc, p, types = epi[-7])
check("type set", grepl("type set", err(ar_read_s12(b12))))
b12 <- file.path(tmp, "b12b.txt"); write_s12(b12, 5, 5, round(fc, 9) * 1.1, signif(p, 3))
sb <- c(S7 = sha[["S7"]], S12 = ar_sha256(b12))
check("published mismatch", grepl("published check failed: fold_change",
  err(ar_run(s7, b12, o2(), sb, exp_n))))
b12 <- file.path(tmp, "b12c.txt"); writeLines("CellType\tnIPF\nAT2\t1", b12)
check("S12 columns", grepl("missing columns", err(ar_read_s12(b12))))

if (n_fail > 0L) quit(status = 1L)
cat("all adams_reference tests passed\n")

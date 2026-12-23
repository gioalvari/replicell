# Run from repo root: Rscript --vanilla stats/tests/test_bandesh_refit.R
# Synthetic data only.
source("stats/bandesh_refit.R")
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

set.seed(7)
mk <- function() {
  cond <- rep(c("ND", "PD", "T2D"), c(17, 14, 17))
  n <- length(cond); g <- 300
  ids <- sprintf("S%02d", sample(n))
  ds <- data.frame(
    Chemistry = sample(rep(c("V2", "V3"), c(12, 36))), Condition = cond,
    Sex = rep(c("F", "M", "M"), 16), BMI = round(runif(n, 20, 40), 1),
    Race = rep(c("AA", "H", "W", "W", "H", "W"), 8),
    HbA1c = runif(n, 5, 9), Age = sample(30:70, n, TRUE), Ncells = 100L,
    row.names = ids, stringsAsFactors = FALSE)
  mu <- matrix(exp(runif(g, 2, 6)), g, n)
  mu[1:5, cond == "T2D"] <- mu[1:5, cond == "T2D"] * 5
  mu[6:10, cond == "T2D"] <- mu[6:10, cond == "T2D"] / 5
  cn <- matrix(rnbinom(g * n, mu = mu, size = 10), g, n)
  cn[11, ] <- 0                                   # dropped by filter
  cn[12, ] <- 0; cn[12, which(cond == "T2D")[1:6]] <- 5   # kept via T2D only (6>5.1)
  cn[13, ] <- 0; cn[13, which(cond == "T2D")[1:5]] <- 5   # dropped (5 !> 5.1)
  cn[14, ] <- 0; cn[14, cond == "PD"] <- 100      # only PD: must be dropped
  cn <- as.data.frame(cn)
  dimnames(cn) <- list(paste0("GENE", seq_len(g)), ids)
  list(Counts = cn, Design = ds)
}
d <- br_validate(mk())
res <- br_edger_fun(d)
out <- br_output(res)
row <- function(gn) out[out$gene == gn, ]

check("output columns", identical(names(out),
  c("gene", "log2fc", "p_value", "fdr", "selected")) && is.logical(out$selected))
check("contrast sign up", all(sapply(paste0("GENE", 1:5), function(x) row(x)$log2fc > 1)))
check("contrast sign down", all(sapply(paste0("GENE", 6:10), function(x) row(x)$log2fc < -1)))
check("selected rule", identical(out$selected,
  abs(out$log2fc) >= 0.585 & out$fdr <= 0.05))
check("design names", identical(colnames(res$design), .BR_DESIGN_NAMES))
check("n 17/17", identical(res$n, c(ND = 17L, T2D = 17L)))
check("filter >30% one group", "GENE12" %in% out$gene && !"GENE13" %in% out$gene &&
  !"GENE11" %in% out$gene)
check("PD-only gene dropped", !"GENE14" %in% out$gene)

# Exact keep order: keep1 then keep2 extras.
cn <- as.matrix(d$Counts); c0 <- d$Design$Condition
r1 <- rowSums(cn[, c0 == "ND"] > 0); r2 <- rowSums(cn[, c0 == "T2D"] > 0)
k <- unique(c(which(r1 > 0.3 * 17), which(r2 > 0.3 * 17)))
check("keep union order", identical(res$keep_order, rownames(cn)[k]))

# PD donors do not influence results.
nopd <- d; w <- d$Design$Condition != "PD"
nopd$Counts <- d$Counts[, w]; nopd$Design <- d$Design[w, ]
nopd$Counts[1, ] <- nopd$Counts[1, ]   # no-op
d2 <- d; d2$Counts[d$Design$Condition == "PD"] <- lapply(
  d2$Counts[d$Design$Condition == "PD"], function(x) x * 3L)
check("PD invariance", isTRUE(all.equal(br_output(br_edger_fun(d2)), out)) &&
  isTRUE(all.equal(br_output(br_edger_fun(nopd)), out)))

# Independent reference with explicit coefficient names.
X <- model.matrix(~0 + factor(c0[w]) + d$Design$Chemistry[w] + d$Design$Sex[w] +
  d$Design$Race[w] + scale(d$Design$BMI[w]) + scale(d$Design$Age[w]))
y <- DGEList(cn[k, w]); y <- calcNormFactors(y); y <- estimateDisp(y, X)
lrt <- glmLRT(glmFit(y, X), coef = NULL, contrast = c(-1, 1, 0, 0, 0, 0, 0, 0))
tb <- lrt$table[out$gene, ]
check("matches reference", isTRUE(all.equal(out$log2fc, tb$logFC)) &&
  isTRUE(all.equal(out$p_value, tb$PValue)) &&
  isTRUE(all.equal(out$fdr, p.adjust(out$p_value, "BH"))))

# Guards.
b <- mk(); b$Design <- b$Design[rev(seq_len(48)), ]
check("key order guard", grepl("different order", err(br_validate(b))))
b <- mk(); rownames(b$Design)[1] <- "ZZ"
check("key mismatch guard", grepl("do not match", err(br_validate(b))))
b <- mk(); b$Counts <- t(b$Counts)
check("orientation guard", nzchar(err(br_validate(b))))
b <- mk(); b$Design$Sex[1] <- "Male"
check("unknown level guard", grepl("Sex", err(br_validate(b))))
b <- mk(); b$Design$Race[b$Design$Race == "AA"] <- "H"
check("positional rename guard", grepl("factor levels", err(br_edger_fun(br_validate(b)))))
b <- mk(); b$Counts[1, 1] <- 0.5
check("non-integer guard", grepl("integers", err(br_validate(b))))
b <- mk(); b$Design$BMI <- NULL
check("missing column guard", grepl("lacks", err(br_validate(b))))
check("not a list guard", nzchar(err(br_validate(1:3))))

# CLI guards: hash before readRDS, no overwrite, version.
tmp <- tempfile("brt"); dir.create(tmp, mode = "0700")
junk <- file.path(tmp, "x.rds"); writeLines("not an rds", junk)
v <- as.character(packageVersion("edgeR"))
check("sha mismatch before readRDS", grepl("SHA256 mismatch",
  err(br_main(c(junk, v, file.path(tmp, "o1"))))))
check("version guard", grepl("expected", err(br_main(c(junk, "0.0.0", file.path(tmp, "o2"))))))
check("no overwrite", grepl("exists", err(br_main(c(junk, v, tmp)))))
check("arg count", grepl("usage", err(br_main(character()))))

# End-to-end on synthetic RDS with the hash constant overridden locally.
syn <- file.path(tmp, "syn.rds"); saveRDS(mk(), syn)
.BR_SHA256 <- br_sha256(syn)
od <- file.path(tmp, "out")
suppressMessages(br_main(c(syn, v, od)))
rt <- read.delim(file.path(od, "refit.tsv"), stringsAsFactors = FALSE)
mf <- readLines(file.path(od, "manifest.txt"))
check("e2e files", identical(names(rt), names(out)) &&
  file.info(od)$mode == as.octmode("700"))
check("manifest content", any(grepl("^utc: ", mf)) && any(grepl("strict", mf)) &&
  any(grepl("sessionInfo", mf)) && !any(grepl("S[0-9]{2}", mf)))
check("manifest hash of tsv", any(mf == paste("refit_tsv_sha256:",
  br_sha256(file.path(od, "refit.tsv")))))
unlink(tmp, recursive = TRUE)

cat(if (n_fail) sprintf("%d FAILED\n", n_fail) else "ALL PASSED\n")
quit(status = as.integer(n_fail > 0))

# Lupus monocyte signature used by the blood calibration (see PROTOCOL.md).
#   Rscript --vanilla validation/blood/make_signature.R DATA_DIR
# Reads DATA_DIR/signature and writes validation/blood/signature.tsv.
suppressPackageStartupMessages(library(edgeR))
dir <- commandArgs(TRUE)[1]
read_counts <- function(...) as.matrix(read.delim(file.path(dir, ...), row.names = 1, check.names = FALSE))
MIN_CELLS <- 100; FDR <- 0.05; MIN_CHANGE <- log2(1.5); MAX_GENES <- 400
d <- read.delim(file.path(dir, "signature", "donors.tsv"))
m <- read_counts("signature", "counts.tsv")
ok <- d$cells >= MIN_CELLS & !is.na(d$age)
d <- d[ok, ]; m <- m[, ok]
healthy <- read.delim(file.path(dir, "healthy", "counts.tsv"), colClasses = c("character", rep("NULL", nrow(read.delim(file.path(dir, "healthy", "donors.tsv"))))))$gene
m <- m[rownames(m) %in% healthy, ] # genes measured in both studies
X <- model.matrix(~ case + age + asian, d)
y <- DGEList(m)
y <- y[filterByExpr(y, X), , keep.lib.sizes = FALSE]
fit <- glmQLFit(normLibSizes(y), X, robust = TRUE)
t <- topTags(glmQLFTest(fit, coef = "case"), n = Inf)$table
t <- t[t$FDR < FDR & abs(t$logFC) >= MIN_CHANGE, ]
top <- function(x) head(x[order(x$PValue), ], MAX_GENES)
up <- top(t[t$logFC > 0, ]); down <- top(t[t$logFC < 0, ])
cat(sum(d$case), "patients,", sum(!d$case), "healthy;", nrow(up), "up,", nrow(down), "down\n")
write.table(data.frame(gene = c(rownames(up), rownames(down)),
                       direction = rep(c("up", "down"), c(nrow(up), nrow(down)))),
            "validation/blood/signature.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

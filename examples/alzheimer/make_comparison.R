# Comparison lists: same source of brains as Mathys et al., people as the unit.
#   Rscript --vanilla examples/alzheimer/make_comparison.R DATA
# For each cell type, takes as many "up" and "down" genes as in mathys.tsv.
suppressPackageStartupMessages(library(edgeR))
dir <- file.path(commandArgs(TRUE)[1], "radc")
MIN_NUCLEI <- 50
mathys <- read.delim("examples/alzheimer/mathys.tsv")
donors <- read.delim(file.path(dir, "donors.tsv"))
out <- lapply(sort(unique(mathys$cell_type)), function(type) {
  m <- as.matrix(read.delim(file.path(dir, paste0(type, ".tsv")), row.names = 1, check.names = FALSE))
  ok <- donors[[type]] >= MIN_NUCLEI
  d <- donors[ok, ]
  d$case <- as.numeric(d$group == "case")
  X <- model.matrix(~ case + age + male, d)
  y <- DGEList(m[, ok])
  y <- y[filterByExpr(y, X), , keep.lib.sizes = FALSE]
  t <- topTags(glmQLFTest(glmQLFit(normLibSizes(y), X, robust = TRUE), coef = "case"), n = Inf)$table
  t <- t[order(t$PValue), ]
  want <- table(factor(mathys$direction[mathys$cell_type == type], c("up", "down")))
  up <- head(t[t$logFC > 0, ], want[["up"]]); down <- head(t[t$logFC < 0, ], want[["down"]])
  s <- rbind(up, down)
  cat(type, ":", sum(d$case), "patients,", sum(!d$case), "controls;", nrow(up), "up,", nrow(down),
      "down;", sum(s$FDR < 0.05), "with FDR < 5%\n")
  data.frame(cell_type = type, gene = rownames(s), direction = ifelse(s$logFC > 0, "up", "down"),
             log2_change = round(s$logFC, 4))
})
write.table(do.call(rbind, out), "examples/alzheimer/comparison.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

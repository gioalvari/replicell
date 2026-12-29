# Intermediate values of the main heart analysis. Called by worked_example.py:
#   Rscript --vanilla report/worked_example.R INPUT_DIR GENE OUT.tsv
# Uses the functions of the software; row 1 of the output is the fit.
# The people shown are those with the median score of each group.
args <- commandArgs(TRUE)
source("stats/workbench.R")
source("stats/R/score.R")
d <- wb_load(args[1])
lc <- signature_logcpm(d$counts)
score <- wb_score(d$counts, d$up, d$down)
level <- rowMeans(lc)
bins <- wb_n_bins(level)
bin <- wb_bins(level, bins)
names(bin) <- rownames(lc)
signature <- c(d$up, d$down)
background <- setdiff(rownames(lc), signature)
# Each gene minus the average of its similar background genes, per person.
similar <- rowsum(lc[background, ], bin[background]) / as.vector(table(bin[background]))
relative <- lc[signature, ] - similar[as.character(bin[signature]), ]
up <- colMeans(relative[d$up, ]); down <- colMeans(relative[d$down, ])
stopifnot(all.equal(unname(up - down), unname(score)))
fit <- wb_fit(d)
gene <- args[2]
out <- data.frame(
  case = d$case, score = score, up = up, down = down,
  reads = d$counts[gene, ], total = colSums(d$counts),
  gene = lc[gene, ], similar = similar[as.character(bin[gene]), ],
  estimate = fit$estimate
)
write.table(out, args[3], sep = "\t", row.names = FALSE, quote = FALSE)

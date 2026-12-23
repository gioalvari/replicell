# Run from repo root: Rscript --vanilla stats/tests/test_secondary.R
# Synthetic data only.
source("stats/R/score.R")
source("stats/R/model.R")
source("stats/R/secondary.R")
suppressPackageStartupMessages(library(edgeR))

n_fail <- 0L
check <- function(name, ok) {
  if (isTRUE(ok)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}
throws <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

set.seed(42)
nd <- 34L
donors <- data.frame(
  pseudonym = sprintf("P%02d", seq_len(nd)),
  diagnosis = rep(c("T2D", "ND"), each = 17),
  age = round(runif(nd, 30, 70)),
  sex = rep(c("female", "male"), 17),
  chemistry = rep(c("v2", "v3", "v3", "v2"), length.out = nd),
  bmi = runif(nd, 20, 35),           # extra column, must be ignored
  stringsAsFactors = FALSE
)
t2d <- donors$diagnosis == "T2D"
ng <- 400L
ids <- sprintf("ENSG%011d", seq_len(ng))
mu <- matrix(rep(exp(runif(ng, 3, 7)), nd), ng, nd)
mu[1:10, t2d] <- mu[1:10, t2d] * 4      # strongly up
mu[11:20, t2d] <- mu[11:20, t2d] / 4    # strongly down
counts <- matrix(rnbinom(ng * nd, mu = mu, size = 20), ng, nd,
                 dimnames = list(ids, donors$pseudonym))
counts[, 3] <- counts[, 3] * 2
counts[77, ] <- 0                       # all-zero mapped gene
counts[78, ] <- 0; counts[78, 1] <- 1   # low-count mapped gene
storage.mode(counts) <- "double"

mapping <- data.frame(
  source_symbol = paste0("S", 1:79),
  direction = c(rep("up", 10), rep("down", 10), rep(c("up", "down"), 29), "up"),
  stable_ensg = c(ids[1:78], "ENSG99999999999"),
  target_feature_name = c(paste0("S", 1:78), ""),
  gencode_versions = "v38",
  match_type = c(rep("exact", 78), "absent_target"),
  include_primary = c(rep("1", 78), "0"),
  include_exact66 = c(rep("1", 78), "0"),
  stringsAsFactors = FALSE
)
mapping <- mapping[c(79, 40:78, 1:39), ]  # non-trivial order

res <- run_secondary(counts, donors, mapping)
prim <- mapping$stable_ensg[mapping$include_primary == "1"]

check("exact columns", identical(names(res),
  c("stable_ensg", "direction", "testable", "log2fc", "p_value", "fdr")))
check("types", is.character(res$stable_ensg) && is.logical(res$testable) &&
  !anyNA(res$testable) && is.numeric(res$log2fc))
check("78 rows in mapping order", nrow(res) == 78 && identical(res$stable_ensg, prim))
check("direction carried", identical(res$direction,
  mapping$direction[mapping$include_primary == "1"]))
r <- function(g) res[res$stable_ensg == g, ]
check("up genes positive and significant",
  all(sapply(ids[1:10], function(g) r(g)$log2fc > 1 && r(g)$fdr < 0.05)))
check("down genes negative and significant",
  all(sapply(ids[11:20], function(g) r(g)$log2fc < -1 && r(g)$fdr < 0.05)))
check("all-zero untestable", !r(ids[77])$testable && is.na(r(ids[77])$log2fc) &&
  r(ids[77])$p_value == 1)
check("low-count untestable", !r(ids[78])$testable && r(ids[78])$p_value == 1)
check("NA log2fc iff untestable", identical(is.na(res$log2fc), !res$testable))
check("BH denominator 78 incl untestables",
  isTRUE(all.equal(res$fdr, p.adjust(res$p_value, "BH"))) &&
  isTRUE(all.equal(res$fdr, pmin(1, rev(cummin(rev(
    res$p_value[order(res$p_value)] * 78 / seq_len(78))))[rank(res$p_value,
    ties.method = "first")]))))
check("BH differs from testable-only family",
  !isTRUE(all.equal(res$fdr[res$testable],
                    p.adjust(res$p_value[res$testable], "BH"))))

# Independent reference: same pipeline written out.
lib <- colSums(counts); k <- rowSums(counts) > 0
nf <- normLibSizes(counts[k, ], lib.size = lib, method = "TMM")
X <- cbind(1, t2d, donors$age - mean(donors$age), donors$sex == "male",
           donors$chemistry == "v3")
y <- DGEList(counts, lib.size = lib, norm.factors = nf)
e <- filterByExpr(y, design = X)
f <- glmQLFit(y[e, , keep.lib.sizes = TRUE], X, legacy = FALSE)
tb <- glmQLFTest(f, coef = 2)$table
tt <- res$testable
check("matches reference", isTRUE(all.equal(res$log2fc[tt],
  tb[res$stable_ensg[tt], "logFC"])) && isTRUE(all.equal(res$p_value[tt],
  tb[res$stable_ensg[tt], "PValue"])))
check("eligibility = filterByExpr", identical(tt, unname(e[res$stable_ensg])))

# Alignment: permuted donor rows and count columns give identical results.
perm <- sample(nd)
check("donor row order invariant",
  isTRUE(all.equal(run_secondary(counts, donors[perm, ], mapping), res)))
check("count column order invariant",
  isTRUE(all.equal(run_secondary(counts[, perm], donors, mapping), res)))
check("gene row order invariant",
  isTRUE(all.equal(run_secondary(counts[rev(seq_len(ng)), ], donors, mapping), res)))

# Failures.
bad <- mapping; bad$stable_ensg[2] <- "ENSG123"
check("invalid ENSG fails", throws(run_secondary(counts, donors, bad)))
bad <- mapping; bad$stable_ensg[2] <- "ENSG88888888888"
check("unmapped ID fails", throws(run_secondary(counts, donors, bad)))
bad <- mapping; bad$stable_ensg[3] <- bad$stable_ensg[2]
check("duplicate ID fails", throws(run_secondary(counts, donors, bad)))
bad <- mapping; bad$direction[2] <- "both"
check("invalid direction fails", throws(run_secondary(counts, donors, bad)))
bad <- mapping; bad$include_primary[2] <- "0"
check("77 primary fails", throws(run_secondary(counts, donors, bad)))
bad <- mapping; bad$include_primary <- ifelse(bad$include_primary == "1", 1, 0)
check("non-character column fails", throws(run_secondary(counts, donors, bad)))
bad <- donors; bad$pseudonym[1] <- "PX"
check("ID join mismatch fails", throws(run_secondary(counts, bad, mapping)))
bad <- donors; bad$diagnosis[1] <- "ND"
check("unbalanced groups fail", throws(run_secondary(counts, bad, mapping)))
bad <- counts; bad[1, 1] <- 0.5
check("non-integer counts fail", throws(run_secondary(bad, donors, mapping)))

cat(if (n_fail) sprintf("%d FAILED\n", n_fail) else "ALL PASSED\n")
quit(status = as.integer(n_fail > 0))

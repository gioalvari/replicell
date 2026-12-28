# Run from repo root: ../replicell-r/env/bin/Rscript --vanilla stats/tests/test_workbench.R
Sys.setenv(WORKBENCH_NO_MAIN = "1")
source("stats/workbench.R")
Sys.unsetenv("WORKBENCH_NO_MAIN")

n_fail <- 0L
check <- function(name, ok) {
  if (isTRUE(ok)) cat("PASS", name, "\n") else {
    cat("FAIL", name, "\n"); n_fail <<- n_fail + 1L
  }
}
near <- function(a, b, tol = 1e-9) isTRUE(all.equal(unname(a), unname(b),
                                                      tolerance = tol))
RS <- file.path(R.home("bin"), "Rscript")
SCRIPT <- normalizePath("stats/workbench.R")
root <- tempfile("wbtest"); dir.create(root)

mk <- function(n_case = 6, n_ctrl = 6, g = 60, k = 0, effect = 0.8, seed = 1) {
  set.seed(seed)
  n <- n_case + n_ctrl
  grp <- rep(c("case", "control"), c(n_case, n_ctrl))
  m <- matrix(rpois(g * n, 80), g, n)
  up <- 1:5; down <- 6:10
  cs <- grp == "case"
  m[up, cs] <- rpois(5 * sum(cs), 80 * 2^effect)
  m[, 2] <- m[, 2] * 3
  m[g, ] <- 0                                  # zero-total background gene
  genes <- sprintf("G%06d", seq_len(g)); donors <- sprintf("D%03d", seq_len(n))
  dimnames(m) <- list(genes, donors)
  cov <- matrix(round(rnorm(n * k), 4), n, k)
  list(m = m, grp = grp, cov = cov, up = genes[up], down = genes[down])
}

write_in <- function(x, dir = tempfile("in", tmpdir = root)) {
  dir.create(dir)
  ct <- data.frame(gene = rownames(x$m), x$m, check.names = FALSE)
  write.table(ct, file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE)
  dn <- data.frame(donor = colnames(x$m), group = x$grp)
  for (j in seq_len(ncol(x$cov))) dn[[paste0("cov", j)]] <- x$cov[, j]
  write.table(dn, file.path(dir, "donors.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE)
  sg <- data.frame(gene = c(x$up, x$down),
                   direction = rep(c("up", "down"), c(length(x$up), length(x$down))))
  write.table(sg, file.path(dir, "signature.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE)
  dir
}

run_cli <- function(dir, out = tempfile("o", tmpdir = root, fileext = ".tsv")) {
  err <- tempfile(tmpdir = root)
  st <- system2(RS, c("--vanilla", shQuote(SCRIPT), shQuote(dir), shQuote(out)),
                stdout = FALSE, stderr = err)
  list(status = st, out = out, err = paste(readLines(err), collapse = "\n"))
}

# Mean of the non-signature genes in each signature gene's expression bin, gene by gene.
o_control <- function(lc, up, down) {
  lev <- rowMeans(lc); n <- length(lev); bins <- max(1, min(20, floor(n / 50)))
  other <- !rownames(lc) %in% c(up, down)
  repeat {
    bin <- ceiling(rank(lev, ties.method = "first") * bins / n)
    ok <- all(sapply(bin[!other], function(b) sum(other & bin == b)) >= 10)
    if (ok || bins == 1) break
    bins <- floor(bins / 2)
  }
  arm <- function(g) rowMeans(sapply(match(g, rownames(lc)), function(i)
    colMeans(lc[other & bin == bin[i], , drop = FALSE])))
  arm(up) - arm(down)
}
# Bell-McCaffrey df: the HC2 variance is the quadratic form y'By.
o_df <- function(X) {
  P <- X %*% solve(crossprod(X)); H <- P %*% t(X); M <- diag(nrow(X)) - H
  B <- M %*% diag(P[, 2]^2 / (1 - diag(H))) %*% M
  sum(diag(B))^2 / sum(diag(B %*% B))
}
# Independent oracle: TMM via DGEList, CPM by hand, OLS + HC2 by hand.
oracle <- function(x) {
  m <- x$m; keep <- rowSums(m) > 0
  y <- edgeR::normLibSizes(edgeR::DGEList(m[keep, ], lib.size = colSums(m)))
  eff <- y$samples$lib.size * y$samples$norm.factors
  pc <- 2 * eff / mean(eff)
  lc <- log2(t((t(m) + pc) / (eff + 2 * pc)) * 1e6)
  s <- colMeans(lc[x$up, , drop = FALSE]) - colMeans(lc[x$down, , drop = FALSE]) -
    o_control(lc, x$up, x$down)
  X <- cbind(1, as.numeric(x$grp == "case"), x$cov)
  XtXi <- solve(crossprod(X)); b <- XtXi %*% crossprod(X, s)
  e <- as.numeric(s - X %*% b); h <- rowSums((X %*% XtXi) * X)
  V <- XtXi %*% crossprod(X * (e / sqrt(1 - h))) %*% XtXi
  df <- o_df(X); se <- sqrt(V[2, 2])
  list(est = b[2], se = se, df = df, p = 2 * pt(-abs(b[2] / se), df), s = s)
}

read_out <- function(p) read.delim(p, colClasses = "character")
COLS <- c("estimate", "se", "df", "ci_low", "ci_high", "p_value", "r_version",
          "edger_version", "sandwich_version")

# 1. No covariates, balanced: exact contract and oracle agreement.
x <- mk(); r <- run_cli(write_in(x)); o <- read_out(r$out); orc <- oracle(x)
check("cli success", r$status == 0)
check("exact columns", identical(names(o), COLS))
check("one row", nrow(o) == 1L && length(readLines(r$out)) == 2L)
check("estimate matches oracle", near(as.numeric(o$estimate), orc$est))
check("HC2 se matches oracle", near(as.numeric(o$se), orc$se))
check("df", near(as.numeric(o$df), 10))
check("p matches oracle", near(as.numeric(o$p_value), orc$p))
q <- qt(0.975, 10)
check("ci", near(as.numeric(o$ci_low), orc$est - q * orc$se) &&
        near(as.numeric(o$ci_high), orc$est + q * orc$se))
check("full precision", nchar(sub("^-", "", o$estimate)) >= 15)
check("versions", o$r_version == as.character(getRversion()) &&
        o$edger_version == as.character(packageVersion("edgeR")))
check("direction: positive effect detected", as.numeric(o$estimate) > 0 &&
        as.numeric(o$ci_low) > 0)
dm <- mean(orc$s[x$grp == "case"]) - mean(orc$s[x$grp == "control"])
check("no-cov estimate = mean difference", near(as.numeric(o$estimate), dm))
# No covariates: h = 1/n_g, so HC2 variance = sum_g var_g / n_g.
v <- tapply(orc$s, x$grp, var); ng <- table(x$grp)
check("no-cov HC2 closed form", near(as.numeric(o$se), sqrt(sum(v / ng))))

# 2. Negative direction and imbalance, covariates.
x2 <- mk(n_case = 4, n_ctrl = 9, k = 2, effect = -1, seed = 3)
r2 <- run_cli(write_in(x2)); o2 <- read_out(r2$out); orc2 <- oracle(x2)
check("imbalanced+cov success", r2$status == 0)
check("imbalanced estimate", near(as.numeric(o2$estimate), orc2$est))
check("imbalanced se", near(as.numeric(o2$se), orc2$se))
check("imbalanced df", near(as.numeric(o2$df), orc2$df) && orc2$df < 13 - 4)
check("negative sign", as.numeric(o2$estimate) < 0)

# 3. Confounding: covariate equal to group -> rank deficient.
x3 <- mk(k = 1); x3$cov[, 1] <- as.numeric(x3$grp == "case")
r3 <- run_cli(write_in(x3))
check("confounded rejected", r3$status != 0 && grepl("rank", r3$err))
check("no output on failure", !file.exists(r3$out))

# 4. Failures with input-independent messages.
fails <- list(
  small_group = function(x) { x$grp[1:3] <- "control"; x },
  bad_group = function(x) { x$grp[1] <- "Case"; x },
  too_many_cov = function(x) { x$cov <- matrix(rnorm(12 * 6), 12, 6); x },
  low_df = function(x) { x <- mk(4, 4, k = 4); x },
  missing_arm = function(x) { x$down <- character(0); x },
  unmapped = function(x) { x$up <- c(x$up, "SECRETGENE"); x },
  degenerate = function(x) { x$m[] <- 50; x },
  no_background = function(x) { x$m <- x$m[c(x$up, x$down), ]; x }
)
for (nm in names(fails)) {
  xf <- fails[[nm]](mk()); rf <- run_cli(write_in(xf))
  check(paste("rejects", nm), rf$status != 0 && !file.exists(rf$out))
  check(paste("no leak", nm), !grepl("D0|G0|SECRET", rf$err))
}

# 5. Leverage: one donor with extreme unique covariate value -> h near 1.
xl <- mk(k = 1); xl$cov[, 1] <- 0; xl$cov[1, 1] <- 1
rl <- run_cli(write_in(xl))
check("leverage rejected", rl$status != 0 && grepl("leverage", rl$err))

# 6. Alignment: donors order differs from counts; file text edits.
xa <- mk(); da <- write_in(xa)
dn <- readLines(file.path(da, "donors.tsv")); writeLines(dn[c(1, 3, 2, 4:13)],
                                                          file.path(da, "donors.tsv"))
check("misaligned donors rejected", run_cli(da)$status != 0)
db <- write_in(mk()); ct <- readLines(file.path(db, "counts.tsv"))
ct[2] <- sub("\t[0-9]+", "\t1.5", ct[2]); writeLines(ct, file.path(db, "counts.tsv"))
check("non-integer counts rejected", run_cli(db)$status != 0)
dc <- write_in(mk(k = 1)); dn <- readLines(file.path(dc, "donors.tsv"))
dn[2] <- sub("[^\t]*$", "", dn[2]); writeLines(dn, file.path(dc, "donors.tsv"))
check("blank covariate rejected (no imputation)", run_cli(dc)$status != 0)
dd <- write_in(mk()); sg <- readLines(file.path(dd, "signature.tsv"))
writeLines(c(sg, sg[2]), file.path(dd, "signature.tsv"))
check("duplicate signature rejected", run_cli(dd)$status != 0)

# 7. CLI paths and permissions.
di <- write_in(mk())
check("missing input dir", run_cli(file.path(root, "nope"))$status != 0)
check("missing output dir",
      run_cli(di, file.path(root, "nodir", "o.tsv"))$status != 0)
check("output is dir", run_cli(di, root)$status != 0)
ro <- file.path(root, "ro"); dir.create(ro); Sys.chmod(ro, "0555")
if (file.access(ro, 2L) != 0L) {
  check("unwritable output dir", run_cli(di, file.path(ro, "o.tsv"))$status != 0)
}
Sys.chmod(ro, "0755")
unr <- write_in(mk()); Sys.chmod(file.path(unr, "counts.tsv"), "0000")
if (file.access(file.path(unr, "counts.tsv"), 4L) != 0L) {
  check("unreadable counts", run_cli(unr)$status != 0)
}
Sys.chmod(file.path(unr, "counts.tsv"), "0644")
check("wrong arg count",
      system2(RS, c("--vanilla", shQuote(SCRIPT), shQuote(di)),
              stdout = FALSE, stderr = FALSE) != 0)
sp <- file.path(root, "dir with space"); dir.create(sp)
check("paths with spaces", run_cli(write_in(mk(), file.path(sp, "in")),
                                   file.path(sp, "o.tsv"))$status == 0)

# 8. No data leakage: output contains no IDs and no extra files.
ok <- run_cli(di); txt <- paste(readLines(ok$out), collapse = "\n")
check("output has no donor/gene ids", !grepl("D0|G0", txt))
check("no temp files left",
      !any(grepl("^\\.wb", list.files(dirname(ok$out), all.files = TRUE))))
check("input files unchanged", identical(sort(list.files(di)),
                                         c("counts.tsv", "donors.tsv", "signature.tsv")))

unlink(root, recursive = TRUE)
cat(if (n_fail) sprintf("%d FAILED\n", n_fail) else "ALL PASS\n")
quit(status = as.integer(n_fail > 0))

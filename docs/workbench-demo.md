# Workbench demo data (fully synthetic)

**All three files in `workbench/public/demo/` are entirely simulated.** They hold
no real donors, no real measurements and no real gene symbols. Gene IDs
(`XSG0100`… `XSG2219`) and donor IDs (`demo_01`… `demo_24`) are invented. Use
them only to try the workbench UI, never as evidence.

## Files and SHA-256

| File | Rows | SHA-256 |
|---|---|---|
| `counts.tsv` | 232 genes × 24 donors | `6f301965216c948ea9748bce00f19bcea2e0e80596324fd6cc0a9c9cc796dab3` |
| `donors.tsv` | 24 donors (`donor`, `group`, `age`) | `ac22512fd6b6f4638caad7dc914bb9af0adb8e5a62e65abc8bdcb171cbf57d44` |
| `signature.tsv` | 12 genes (6 `up`, 6 `down`) | `6e12ff3c49b76d6cee8b15eeaad2d774f58cd5aaf47237f9d794f02be6c3953f` |

Tab-separated, UTF-8, LF line endings, no BOM.

## Data-generating process

NumPy `default_rng(20261222)`, calls in this order:

1. Groups: 13 `case` and 11 `control`, randomly permuted across 24 donors.
2. Age: `round(Normal(55, 10))`, integer years (range 35–75). It is the only
   adjustment column.
3. Library sizes: `LogNormal(log 4e5, 0.35)` (observed totals 198,003–737,597).
4. Genes: 12 signature genes `XSG0100`–`XSG0111` (first 6 up, next 6 down)
   plus 220 background genes `XSG2000`–`XSG2219`. Baseline proportions are
   `LogNormal(log(1/232), 1.2)`, renormalised to sum to 1.
5. Per donor: the mean of each gene is the baseline multiplied by
   `exp(lfc·case + 0.004·(age−55)·[signature gene] + e_g + s·arm)`.
   - `lfc` is +0.12 for up genes, −0.12 for down genes and 0 for background genes.
   - `e_g ~ Normal(0, 0.3)` is gene-level donor noise.
   - `s ~ Normal(0, 0.12)` is one donor-level shift, added to the up genes and
     subtracted from the down genes.
   - The means are rescaled to the donor's library size.
   - Counts are drawn as `Poisson(Gamma(shape 20, scale mean/20))`, a negative
     binomial with dispersion 0.05.

The true effect is modest and positive (about 0.35 log2 units on the score
before noise). No gene has zero total counts.

## Independent reference values

Computed with the independent functions in `stats/tests/test_workbench_robustness.R`,
not with `stats/R/score.R` or the workbench engine (R 4.5.3, edgeR 4.10.7):

- TMM factors from `normLibSizes(DGEList(counts[rowSums>0, ]), "TMM")`, applied
  to all genes. Scores use `cpm(log = TRUE, prior.count = 2)`.
- Score per donor = mean(up genes) − mean(down genes), minus the mean of the
  background genes in the expression bin of each signature gene.
- OLS of the score on an intercept, `case` (1 for case, 0 for control) and
  `age`.
- HC2 variance computed directly as
  `(XᵀX)⁻¹ Xᵀ diag(e²/(1−h)) X (XᵀX)⁻¹`.
- Two-sided t test with Satterthwaite df.

Contrast: case minus control, adjusted for age.

| Quantity | Value |
|---|---|
| n_case / n_control | 13 / 11 |
| n_genes, n_up, n_down | 232, 6, 6 |
| estimate | 0.3076629737 |
| se (HC2) | 0.1576172712 |
| df | 14.649453 (residual: 21) |
| p_value | 0.07032767105 |
| ci_low (95%) | −0.0289918194 |
| ci_high (95%) | 0.6443177667 |
| verdict (expected `positive`) | `inconclusive` |

Maximum leverage is 0.3846, and the SD of the donor scores is 0.391. A
regression test should match these values to about 1e-6.

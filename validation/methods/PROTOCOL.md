# Replicell against existing methods: protocol

Written and committed before the simulation. A short pilot with another seed checked
that every method runs, how long it takes and that it points the right way when the
true difference is large. Its error rates were not looked at.

## Question

On the same patients, how do Replicell and methods already in use compare in false
alarms and in true differences found? If a simpler method does as well, we will say so.

## Data

The 44 adults with dilated cardiomyopathy of the
[calibration study](../calibration/README.md), split at random into "cases" and
"controls", and the 687-gene heart signature. True differences are made by removing
reads at random from the up genes of controls and the down genes of cases.

| Scenario | Donors per group |
|---|---|
| No difference | 4, 6, 10, 20 |
| No difference, 50 nuclei in cases and 200 in controls | 10 |
| True difference of 0.5 and of 1.0 log2 units per gene | 4, 6, 10, 20 |

2,000 repeats per scenario. All methods see the same donors and, for uneven nuclei, the
same nuclei. No method adjusts for age or sex, so that all test the same comparison.

## Methods

| Name | What it does | Unit |
|---|---|---|
| `replicell` | Verdict of version 0.8: donor score, HC3 interval | donors |
| `ordinary_t` | The same score with an ordinary two-sample *t* test | donors |
| `cell_test` | scanpy `score_genes` per nucleus (the Seurat approach), up minus down, then a Wilcoxon test across nuclei | nuclei |
| `cell_mean` | The same nucleus scores averaged per donor, then a *t* test | donors |
| `fry` | limma-voom and `fry`, genes weighted +1 or -1 | donors |
| `replicell_random` | Replicell's comparison with random genes | genes |
| `camera` | limma-voom and `camera` with its default correlation (0.01) | genes |
| `camera_estimated` | The same with the correlation estimated from the data | genes |

`camera` has no option for genes of opposite direction, so the expression of down genes
is multiplied by -1 first. The last three methods ask a different question: do these
genes change more than other genes? They are compared with each other, not with the
first five.

limma's usual filter (`filterByExpr`) drops weakly expressed genes, so its methods see only
part of the signature; the number is reported.

Nucleus scores use scanpy's defaults and are computed once on all 44 patients. With a
true difference, the case and control versions of every nucleus are scored together,
so they share the same control genes.

## Measures

1. **False alarm:** two-sided p at or below 0.05 in either direction. Expected 5%. For
   Replicell this is the interval excluding zero; for random genes, a one-sided p at or
   below 0.025 in either direction.
2. **Found:** the same, in the correct direction, when a difference exists.
3. **Found at equal false alarms:** as above, but each method uses the threshold at which
   it gives exactly 5% false alarms with the same number of donors. This removes the
   advantage of a method that raises more false alarms.

## Rules

False alarms: **problem** if the 95% Wilson interval lies above 5%, **serious problem**
if the rate is also above 7.5%, **too cautious** if the interval lies below 5%.

For the first five methods, compared with `replicell` on the average of measures 2 and 3
over the eight scenarios with a difference:

- **Better:** no problem in any scenario without a difference, and at least 3 points more
  on both measures.
- **Equivalent:** no problem, and within 3 points on both.
- **Not usable as is:** a serious problem in any scenario.
- Anything else is described without a label.

The same rules compare `camera` and `camera_estimated` with `replicell_random`.

Every rate is published. The software is not changed in this study: if another method is
better, adopting it needs its own protocol and new seeds.

## What this cannot show

The data are real, but come from one tissue, one cell type, one signature and 44 people.
Cases and controls vary equally by construction. The true differences affect all
signature genes by the same amount, which suits methods that average genes. We expect
`cell_test` to do badly, because this is already known (Squair et al. 2021,
[doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)).

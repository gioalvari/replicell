# How often is Replicell wrong? Protocol

Written and committed before the simulation. A 24-repeat pilot with a different
seed was run first to check the code, the running time and how many designs are
refused; its error rates were not looked at.

## Question

With few donors, how often does the full analysis report a difference that is not
there, and how often does it miss one that is?

## Data

Donor totals from the [heart example](../../examples/heart-dcm/README.md): 44
adults with dilated cardiomyopathy, fibroblast nuclei, 32,383 genes, and its
687-gene signature. Only **patients** are used, so the true difference between two
groups drawn at random is zero while real donor variation, gene correlation, age,
sex and sequencing depth are kept.

Each repeat draws donors without replacement, labels them "case" and "control" at
random and calls the R functions shipped with Replicell. Before starting, the
script must reproduce the published heart estimate. 2,000 repeats per scenario.

## Scenarios

| Scenario | Donors per group |
|---|---|
| No difference, age and sex adjusted | 4, 6, 10, 20, and 6 against 20 |
| No difference, no adjustment | 4 |
| No difference, 60 random genes of the signature | 6, 10 |
| No difference, 50 nuclei per donor in both groups | 10 |
| No difference, 50 nuclei in cases and 200 in controls | 10 |
| True difference of 0.5 and 1.0 (log2 units) | 4, 6, 10, 20 |
| No difference, 3 cohorts of 6 per group and 5 cohorts of 4, pooled, no adjustment | 6, 4 |

True differences are created by randomly removing reads: up genes in controls,
down genes in cases. Nuclei are subsampled from donors with at least 250.

## Measures

Designs the software refuses are counted and left out of the rates.

1. **False alarm:** the 95% interval excludes zero with no true difference.
   Expected 5%. "Supported" (excluded in the expected direction): 2.5%.
2. **Random-gene comparison:** p at or below 0.05 with no true difference.
   Expected 5%.
3. **Both:** supported and more extreme than random genes.
4. **Detection** and **coverage** when a difference exists. Coverage is measured
   against the average estimate, because the score shrinks changes in weakly
   expressed genes; that average is reported too.
5. With 50 against 200 nuclei: also the interval adjusted for depth.

## Rules for reading the result

For false alarms with 2,000 repeats, Monte Carlo error is about 0.5 points.

- **Problem:** the 95% Wilson interval of a rate lies entirely above its expected
  value.
- **Serious problem:** the rate is also more than 1.5 times the expected value.
- **Too cautious:** the Wilson interval lies entirely below the expected value.

Every scenario is reported, whatever it shows. If a problem appears, the method
is not changed in this study: a fix would need its own protocol and new seeds.

## What this cannot show

One tissue, one cell type, one signature and one protocol. Repeats reuse the same
44 people, most heavily with 20 per group. Cases and controls have the same
variability by construction. Bias from drugs, tissue handling or cell-type
labelling is not simulated.

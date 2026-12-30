# Paired mode on real longitudinal pairs: protocol

Written and committed in the repository before running.

## Why

Until now, paired mode (`stats/paired_score.R`) had been tested only on simulated pairs
made from heart nuclei. No real paired dataset had been used to measure its false-alarm
rate, and sensitivity to the single random seed used in `pr_equalise()` had not been
quantified. Paired mode is therefore marked experimental. This study tests it on real
biological pairs from another tissue.

## Data

89 healthy adults from the Sound Life longitudinal cohort (Gong et al. 2025,
[doi:10.1038/s41586-025-09686-5](https://doi.org/10.1038/s41586-025-09686-5), CELLxGENE
collection `e9360edf-b0b7-4e01-bce8-e596814f13e7`), each with two separate blood draws
seven days apart (`Immune Variation Day 0` and `Immune Variation Day 7`, no vaccination
or intervention) and at least 50 CD14-positive classical monocytes in each visit (88 pairs
have at least 400 in both). Across real pairs, the median larger-to-smaller ratio is
1.20× in cell count (90th percentile 1.81×, max 12.29×) and 1.23× in reads (90th
percentile 2.14×, max 10.72×).

**Signature:** the 172-gene lupus monocyte signature from `validation/blood/signature.tsv`
(130 up, 42 down; all 172 mapped).

## Tests

1. **False alarms on real pairs (7 null scenarios, 2,000 repeats each, seed `20261237`):**
   In each repeat, each donor's two visits are randomly assigned to case and control with
   probability 0.5. Scenarios: `n = 6, 10, 20, 40` pairs using all cells (with real depth
   differences), plus `n = 10` pairs with 50 vs 200, 50 vs 400, and 200 vs 400 cells drawn
   from the two visits. Both the shipped equalised fit (`pr_equalise`) and the raw fit
   without equalisation are recorded on the same repeats.
2. **True differences found (7 effect scenarios, 2,000 repeats each):**
   Binomial thinning of 0.25 and 0.5 log2 units per gene (0.5 and 1.0 up-minus-down) at
   `n = 6, 10, 20` pairs (all cells) and 0.5 log2 units per gene at `n = 10` with 50 vs
   200 cells.
3. **Thinning-seed sensitivity:** 200 real 10-pair studies in each of four settings
   (null and 0.5-per-gene effect, all cells and 50 vs 200 cells), each refitted with 50
   distinct thinning seeds. We report median and 95th-percentile `SD(estimate) / SE` and
   the share of studies whose verdict flips across seeds.
4. **Descriptive sanity check:** unflipped `Day 7 minus Day 0` across all 89 pairs.

## Rules for graduating from experimental

One-sided false alarms (`higher` and `lower`, expected 2.5% each, 14 rates across the 7
null scenarios): **problem** if the 95% Wilson interval lies above 2.5%; **serious
problem** if the rate is also above 3.75%.

Paired mode graduates from experimental only if both hold:

1. **False alarms:** zero serious problems and at most 1 problem among the 14 rates.
2. **Seed stability:** in both `50 vs 200` seed-sensitivity settings, median
   `SD(estimate) / SE < 0.15` and verdict flip rate `< 5%`.

All results are published either way. If either rule fails, paired mode remains
experimental and the report and README state why.

**What was seen before this commit:** donor counts, cell/read ratios, signature mapping,
and a 10-repeat technical pilot with seed 1 checked only for errors and run time. No
error rate or seed-sensitivity figure was looked at.

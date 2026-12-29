# A less cautious verdict (version 0.9)

**The new verdict finds more true differences without exceeding the expected false
alarms overall, and no longer leans clearly one way at 50 against 200 nuclei. It was
adopted under the rules in [PROTOCOL.md](PROTOCOL.md), fixed before the run.**

Every rate is in [results.json](results.json). 2,000 repeats per scenario on 44 real
patients split at random.

## Results

False "higher" and false "lower" results should each be 2.5%.

| No true difference | 0.8: higher / lower | 0.9: higher / lower |
|---|---:|---:|
| 4 per group | 1.1% / 1.1% | 2.2% / 2.6% |
| 6 per group | 1.7% / 1.9% | 2.4% / 2.7% |
| 10 per group | 1.8% / 2.2% | 2.4% / 2.7% |
| 20 per group | 1.2% / 2.8% | 1.4% / 3.2% |
| 4 per group, adjusted for age and sex | 1.0% / 1.1% | 1.2% / 1.6% |
| 6 per group, adjusted | 0.9% / 0.8% | 1.3% / 1.7% |
| 10 per group, adjusted | 1.4% / 1.8% | 1.9% / 2.4% |
| 6 against 20 | 2.7% / 1.7% | 2.4% / 1.5% |
| 6 against 20, adjusted | 1.9% / 1.8% | 2.0% / 2.0% |
| 6 against 20, smaller group more variable | 2.9% / 2.5% | 2.6% / 2.1% |
| 50 against 200 nuclei | 1.2% / 3.0% | 2.2% / 2.9% |
| 50 against 400 nuclei | 0.9% / **4.5%** | 1.9% / **3.3%** |
| 200 against 400 nuclei | 1.5% / 2.0% | 2.1% / 2.2% |
| 50 against 200, adjusted | 0.8% / 2.6% | 1.4% / 2.7% |
| Half the reads in cases | 1.6% / 1.7% | 2.3% / 2.0% |
| 50 against 200, 60 genes | 1.3% / 3.5% | 2.3% / 2.8% |
| 60 genes | 1.9% / 2.2% | 2.4% / 2.8% |

| True difference found | 0.8 | 0.9 |
|---|---:|---:|
| 0.25 log2 units per gene, 4 / 6 / 10 / 20 per group | 10 / 16 / 29 / 60% | 15 / 21 / 33 / 62% |
| 0.5 log2 units per gene, 4 / 6 / 10 / 20 per group | 32 / 56 / 86 / 100% | 42 / 63 / 89 / 100% |
| 0.5, 6 per group, adjusted | 33% | 44% |
| 0.5, 50 against 200 nuclei | 67% | 77% |
| 0.5 in the opposite direction, 50 against 200 | 81% | 80% |

**Correction, 29 December 2026.** This page used to call these changes "0.5 and 1.0 log2
units per gene". Those are the distances between up and down genes; each gene changed by
half as much, 0.25 and 0.5. The simulations and the shares are the same.

Averaged over the first two rows, detection rises by 4.2 points. The random-gene check
changes little: its rates stay at or below 5.5%, and it finds 0.7 points less.

## What remains

- **50 against 400 nuclei is still a problem** by our definition: 3.3% false "lower"
  results (interval 2.6% to 4.1%) instead of 2.5%. The lean is smaller, not gone.
- **With covariates and few donors it is still cautious** (about 3% in total).
- **More true differences partly means more alarms.** The old interval raised too few;
  the new one uses the allowance it had left.
- **Same patients.** The method was chosen on these 44 people. New nuclei draws do not
  make this an independent test. The later
  [test on blood](../blood/README.md) is, and it confirmed the result.
- **Estimates changed slightly**, because the score is now relative to similar genes.

## Several cohorts

Not part of the protocol, checked afterwards because pooling uses the new intervals: with
no true difference, the pooled interval excluded zero in 1 of 2,000 repeats with three
cohorts of 6 + 6 donors, and in 2.0% with five cohorts of 4 + 4. Pooling is still cautious.

## Rerun

```bash
python validation/calibration/prepare.py DATA --cells 50 200 400 --min-cells 400 --seed 20261230
Rscript --vanilla validation/verdict/simulate.R DATA verdict.tsv 2000
python validation/verdict/summarize.py verdict.tsv validation/verdict/results.json
```

The earlier studies in [calibration](../calibration/README.md),
[random-sets](../random-sets/README.md) and [methods](../methods/README.md) describe
versions 0.7 and 0.8. Their scripts call the shipped functions, so run them at commit
`2e9a0a4` to repeat their numbers.

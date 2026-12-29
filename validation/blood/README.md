# Version 0.9 on a second tissue: blood monocytes

**Version 0.9 is confirmed on blood, in healthy adults and in women with lupus, under
the rules in [PROTOCOL.md](PROTOCOL.md), fixed before the run.** Two of its 68 verdict
error rates are slightly too high, both in the lupus group.

Every rate is in [results.json](results.json): 28 scenarios, 2,000 repeats each, in each
group. Nothing in the method was changed for this tissue.

## No true difference

People are split at random. False "higher" and false "lower" results should each be 2.5%.
Bold: a problem by our definition (the 95% interval of the rate is above 2.5%).

| Version 0.9, higher / lower | Healthy adults | Lupus |
|---|---:|---:|
| 4 per group | 2.6% / 2.2% | 2.5% / 2.7% |
| 6 per group | 2.3% / 2.0% | **3.3%** / 2.4% |
| 10 per group | 2.4% / 2.5% | 2.4% / 2.3% |
| 20 per group | 2.5% / 2.5% | 2.1% / 3.0% |
| 4 per group, adjusted | 1.5% / 1.3% | 2.8% / 1.5% |
| 6 per group, adjusted | 1.9% / 1.8% | 2.1% / 2.4% |
| 10 per group, adjusted | 1.7% / 1.6% | 2.7% / 3.0% |
| 6 against 20 | 1.3% / 2.9% | 2.1% / 2.9% |
| 6 against 20, adjusted | 1.6% / 2.5% | 2.3% / 2.9% |
| 6 against 20, smaller group more variable | 3.1% / 2.9% | 2.2% / 2.7% |
| 50 against 200 cells | 3.0% / 2.2% | 2.3% / 2.2% |
| 50 against 400 cells | 2.6% / 2.0% | 2.8% / 2.5% |
| 200 against 400 cells | 2.6% / 1.7% | 2.2% / 3.0% |
| 50 against 200, adjusted | 2.4% / 2.2% | 2.6% / 2.2% |
| Half the reads in cases | 2.8% / 2.2% | **3.2%** / 2.4% |
| 50 against 200, 60 genes | 2.2% / 2.6% | 2.5% / 2.2% |
| 60 genes | 3.1% / 2.7% | 2.4% / 2.5% |

"Adjusted" means age and sex for healthy adults, age and ancestry for lupus.

- **Total false alarms** are 2.8% to 6.0%, against an expected 5%.
- **The two problems** are 3.3% and 3.2% instead of 2.5%. Their intervals start just above
  the limit (2.56% and 2.51%). Among 68 rates, one or two would be expected by chance
  even if every true rate were exactly 2.5%.
- **50 against 400 cells** was the only problem in the heart. Here it is within the limits.
- **Random-gene check:** no problem; its highest rate is 5.8%, against an expected 5%.

## True differences found

| | Healthy, 0.8 | Healthy, 0.9 | Lupus, 0.8 | Lupus, 0.9 |
|---|---:|---:|---:|---:|
| 0.25 log2 units per gene, 4 / 6 / 10 / 20 per group | 14 / 27 / 49 / 80% | 22 / 34 / 54 / 83% | 6 / 7 / 15 / 31% | 9 / 10 / 18 / 33% |
| 0.5 log2 units per gene, 4 / 6 / 10 / 20 per group | 54 / 77 / 97 / 100% | 65 / 82 / 98 / 100% | 14 / 28 / 49 / 85% | 20 / 34 / 54 / 87% |
| 0.5, 6 per group, adjusted | 61% | 69% | 20% | 26% |
| 0.5, 50 against 200 cells | 94% | 94% | 45% | 50% |

**Correction, 29 December 2026.** This page used to call these changes "0.5 and 1.0 log2
units per gene". Those are the distances between up and down genes; each gene changed by
half as much, 0.25 and 0.5. The simulations and the shares are the same.

Over the first two rows, version 0.9 finds 5.0 points more in healthy adults and
3.7 points more in lupus.

**How many donors you need depends on how much people differ.** With 6 per group, the same
change is found 82% of the time in healthy adults and 34% in lupus. Lupus patients differ a
lot in interferon genes, which are a large part of this signature.

## Limits

- One cell type and one signature. The heart and blood results may not extend to every
  tissue.
- The lupus signature was chosen partly with patients who are also split here. This cannot
  create false alarms between random halves, but it makes the lupus group a demanding
  case, not a typical one.
- As before, groups are equal by construction: bias from drugs, batches or cell labelling
  is not included. Paired and pooled analyses were not tested on blood.
- The computer shut down after 8 of the 56 runs. They were kept and the others were
  resumed with the seeds already fixed; no rate was read before the end.

## Rerun

Needs 16 GB of downloads and about 2 hours on 12 cores.

```bash
python validation/blood/prepare.py DATA
Rscript --vanilla validation/blood/make_signature.R DATA
export SIGNATURE=validation/blood/signature.tsv SEED=40261233
for g in healthy lupus; do
  Rscript --vanilla validation/verdict/simulate.R DATA/$g DATA/$g.tsv 2000
done
python validation/blood/summarize.py DATA
```

Data: [Gong et al. 2025](https://doi.org/10.1038/s41586-025-09686-5) and
[Perez et al. 2022](https://doi.org/10.1126/science.abf1970), from CZ CELLxGENE.

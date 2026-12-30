# Replicell against existing methods

**Testing single nuclei gave false alarms in more than 90% of comparisons. Replicell v0.9
kept false alarms near 5% across all five null scenarios and found more true differences
than `limma fry` and averaged per-nucleus scores. In balanced, unadjusted two-group
designs it is algebraically identical to an ordinary *t* test on the same score.**

The same 44 real heart patients were split at random 2,000 times per scenario, 13
scenarios. The v0.9 rules were fixed in [PROTOCOL-v09.md](PROTOCOL-v09.md) before the run;
every rate is in [results-v09.json](results-v09.json). The earlier v0.8 comparison that
motivated version 0.9 is preserved in [PROTOCOL.md](PROTOCOL.md) and
[results.json](results.json).

## Results (version 0.9)

False alarms should be 5%. "Found" is the average over eight scenarios with a true
difference (0.25 and 0.5 log2 units per gene). "At equal false alarms" gives every method
exactly 5%, so a method gains nothing by raising more alarms.

| Is there a difference between groups? | False alarms, 4 to 20 donors | 50 against 200 nuclei | Found | Found at equal false alarms |
|---|---:|---:|---:|---:|
| **Replicell v0.9** | 4.6% to 5.1% | 5.5% | 53.1% | 53.5% |
| Ordinary *t* test, same score | 4.6% to 5.1% | 5.5% | 53.1% | 53.5% |
| Mean of nucleus scores per donor, *t* test | 4.2% to 4.9% | 5.2% | 42.6% | 44.2% |
| limma `fry` | 5.2% to 6.1% | 3.7% | 47.2% | 45.4% |
| Test across nuclei (Wilcoxon) | **92.3% to 92.9%** | **74.1%** | 88.6% | 36.3% |

| Do these genes stand out from others? | False alarms, 4 to 20 donors | 50 against 200 nuclei | Found | Found at equal false alarms |
|---|---:|---:|---:|---:|
| **Replicell v0.9, random genes** | 3.9% to 4.5% | 4.3% | 54.2% | 56.6% |
| limma `camera`, estimated correlation | 4.8% to 6.8% | 4.5% | 53.3% | 51.4% |
| limma `camera`, default correlation | **64.9% to 68.9%** | **58.7%** | 88.3% | 56.1% |

By the protocol, the test across nuclei and `camera` with its default setting are "not
usable as is" here. `ordinary_t` is "equivalent" to `replicell`; no other method is
"better" or "equivalent".

## What this means

- **Never treat nuclei as independent people.** At equal false alarms the test across
  nuclei was also the worst at finding true differences.
- **Version 0.9 closed the caution gap of v0.8.** In v0.8 (HC3), Replicell was too
  cautious in all four equal-size null scenarios (2.1% to 4.0%) and found 48.8% of true
  differences. In v0.9 (HC2 + Satterthwaite df + background-adjusted score), false alarms
  are 4.6% to 5.1% and detection rises to 53.1%—outperforming `fry` (47.2%) and averaged
  nucleus scores (42.6%).
- **Why Replicell v0.9 and `ordinary_t` are identical here.** When two groups have equal
  size and no covariates, HC2 standard errors and Satterthwaite degrees of freedom reduce
  algebraically to the ordinary pooled two-sample *t* test. The benefit of HC2 +
  Satterthwaite appears when groups are unequal in size or variance, or when covariates
  are adjusted for (see [verdict](../verdict/README.md)).
- **Directional lean with 50 against 200 nuclei.** Total false alarms were 5.5% (within
  nominal 5%), split into 1.9% higher and 3.6% lower (expected 2.5% each). Subtracting
  expression-matched background genes reduced the directional lean compared with v0.8
  (4.5% lower), though a small residual lean remains in this draw.
- **`camera` needs an estimated correlation for a signature like this one.** Its default
  assumes that genes in a set vary almost independently. Disease genes do not. Even with
  estimated correlation, `camera` had a small excess at 4 donors per group (6.8%) and
  found 5.2 points less than `replicell_random` at equal false alarms.

## Limits

- One tissue, one cell type, one signature and the same 44 people.
- Every signature gene changes by the same amount, which favours methods that average
  genes. Results could differ if only a few genes changed.
- limma's usual filter kept about 300 to 340 of the 687 genes (136 with uneven nuclei).
  That is how it is normally used, but it lowers what `fry` and `camera` can find.
- The methods answer related questions, not identical ones, and each was run with common
  settings, not tuned.
- We wrote both Replicell and this comparison.

## Run it again

From the repository root, with R, edgeR, sandwich and limma:

```bash
uv run --frozen --extra anndata --with scanpy==1.11.5 python validation/methods/prepare.py data
Rscript --vanilla validation/methods/simulate-v09.R data replicates-v09.tsv
python validation/methods/summarize.py replicates-v09.tsv results-v09.json
```

About 65 minutes with 12 processes on an M4 Pro.

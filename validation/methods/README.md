# Replicell against existing methods

> **About version 0.8.** Version 0.9 changed the verdict: see [verdict](../verdict/README.md).
> To repeat the numbers below, run the scripts at commit `2e9a0a4`.

**Testing single nuclei gave false alarms in more than 90% of comparisons. Replicell
kept them at or near 5% and found more true differences than two other donor-level
methods. An ordinary *t* test on Replicell's own score found slightly more, but
raised too many false alarms when cell numbers were uneven.**

The same 44 real patients were split at random 2,000 times per scenario, 13 scenarios.
The rules were fixed in [PROTOCOL.md](PROTOCOL.md) before the run; every rate is in
[results.json](results.json).

## Results

False alarms should be 5%. "Found" is the average over eight scenarios with a true
difference. "At equal false alarms" gives every method exactly 5%, so a method gains
nothing by raising more alarms.

| Is there a difference between groups? | False alarms, 4 to 20 donors | 50 against 200 nuclei | Found | Found at equal false alarms |
|---|---:|---:|---:|---:|
| **Replicell** | 2.1% to 4.0% | 5.4% | 48.8% | 53.6% |
| Ordinary *t* test, same score | 4.4% to 5.2% | 6.3% | 53.2% | 53.6% |
| Mean of nucleus scores per donor, *t* test | 4.2% to 4.9% | 5.2% | 42.7% | 44.2% |
| limma `fry` | 5.3% to 6.1% | 3.7% | 47.2% | 45.4% |
| Test across nuclei (Wilcoxon) | **92.4% to 92.9%** | **74.1%** | 88.6% | 36.2% |

| Do these genes stand out from others? | False alarms, 4 to 20 donors | 50 against 200 nuclei | Found | Found at equal false alarms |
|---|---:|---:|---:|---:|
| **Replicell, random genes** | 4.1% to 4.7% | 4.6% | 55.1% | 56.6% |
| limma `camera`, estimated correlation | 4.8% to 6.7% | 4.5% | 53.3% | 51.3% |
| limma `camera`, default correlation | **64.9% to 68.7%** | **58.5%** | 88.3% | 56.2% |

By the protocol, the test across nuclei and `camera` with its default setting are "not
usable as is" here. No method is "better" or "equivalent".

## What this means

- **Never treat nuclei as independent people.** At equal false alarms the test across
  nuclei was also the worst at finding true differences.
- **Replicell is a little too cautious with few donors.** With 4 per group and the
  larger change it found 31%, against 42% for the ordinary *t* test. In groups of equal
  size the two rank results identically, so the whole gap is caution.
- **Uneven nuclei still push the verdict to one side.** With 50 against 200, most of
  Replicell's false alarms (89 of 108) said the group with fewer nuclei was lower: 4.5%
  in that direction, against an expected 2.5%. The total stays near 5% only because the
  other direction is rare. We had not looked at directions for this verdict before.
- **`camera` needs an estimated correlation for a signature like this one.** Its default
  assumes that genes in a set vary almost independently. Disease genes do not.

The detection rates are higher than in the [calibration study](../calibration/README.md)
because nothing is adjusted here. With 6 donors per group and the larger change,
Replicell found 55% without adjustment and 35% when adjusting for age and sex. Dropping
a real confounder to gain power would be a mistake; with very few donors, adjust only
for what is needed.

## Limits

- One tissue, one cell type, one signature and the same 44 people.
- Every signature gene changes by the same amount, which favours methods that average
  genes. Results could differ if only a few genes changed.
- limma's usual filter kept about 300 to 340 of the 687 genes (136 with uneven nuclei).
  That is how it is normally used, but it lowers what `fry` and `camera` can find.
- The methods answer related questions, not identical ones, and each was run with common
  settings, not tuned.
- We wrote both Replicell and this comparison.

## Next

The software is not changed here. A less cautious interval is worth testing, but only
together with a correction for uneven nuclei, and with its own protocol and new seeds.

## Run it again

From the repository root, with R, edgeR, sandwich and limma:

```bash
uv run --frozen --extra anndata --with scanpy==1.11.5 python validation/methods/prepare.py data
Rscript --vanilla validation/methods/simulate.R data replicates.tsv
python validation/methods/summarize.py replicates.tsv results.json
```

About 80 minutes with 12 processes on an M4 Pro, partly on battery.

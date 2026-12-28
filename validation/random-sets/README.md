# Uneven cells: the defect and its correction

> **About version 0.8.** Version 0.9 changed the verdict: see [verdict](../verdict/README.md).
> To repeat the numbers below, run the scripts at commit `2e9a0a4`.

**When one group has fewer cells than the other, older versions of Replicell could
raise false alarms. Version 0.8 corrects the random-gene check and the paired
verdict. The verdict between different people was not changed.**

Later, the [comparison with other methods](../methods/README.md) found that this verdict
also leans slightly to one side when cells are very uneven (4.5% instead of 2.5%).

## The problem

With few cells, many genes have 0, 1 or 2 reads and their log expression is slightly
distorted. If only one group has few cells, all its scores shift a little. The shift
is technical, but two parts of Replicell could mistake it for a signal:

- **Random-gene check:** random sets are very stable, so a tiny shift looked large for
  them but not for the signature.
- **Paired verdict:** two samples of one person are so similar that the shift alone
  could be enough for a verdict.

## The correction

- **Random-gene check:** the average shift of the random sets is subtracted first.
- **Paired verdict:** reads are removed at random from the deeper sample of each pair
  until both have the same number.
- **Random-gene check in pairs:** switched off when cells or reads are uneven.

## False alarms before and after

2,000 repeats per row, expected 5%. For random genes, the worse direction is shown.

| Different people: random-gene check | Before | After |
|---|---:|---:|
| 50 against 70 nuclei | 8.7% | 4.8% |
| 50 against 200 | 29.5% | 4.7% |
| 50 against 400 | 41.6% | 4.8% |
| 200 against 400 | 10.7% | 5.0% |
| All nuclei | 4.7% | 4.0% |
| All nuclei, half the reads in cases | 8.5% | 5.6% |
| 50 against 200, 60-gene signature | 6.8% | 4.7% |

| Pairs: main verdict | Before | After |
|---|---:|---:|
| Same donor, 50 against 50 nuclei | 6.0% | 5.6% |
| Same donor, 50 against 70 | 6.4% | 4.9% |
| Same donor, 50 against 100 | 10.9% | 5.9% |
| Same donor, 50 against 200 | 20.5% | 4.2% |
| Same donor, 200 against 400 | 15.3% | 5.6% |
| Large variation, 50 against 50 | 4.3% | 4.2% |
| Large variation, 50 against 200 | 6.3% | 5.8% |

True differences are still found: 90.5% against 90.3% for the random-gene check with
all nuclei, and 69.4% against 69.9% for the paired verdict with 50 nuclei each.

## What did not go as planned

- The [first protocol](PROTOCOL.md) **rejected** the first fix, because it failed in
  uneven pairs ([results.json](results.json)). We then changed the rule after seeing
  the results, wrote a [second protocol](PROTOCOL-2.md) and tested it on new random
  draws ([results-2.json](results-2.json)).
- In that second run every rate was within the rules, but one of the six for the
  random-gene check in pairs was above 5%: 6.8% with 50 against 70 nuclei. It is still
  shown when the imbalance is this small.
- Housekeeping genes did not solve the problem: they correct the overall scale, not
  the distortion of weakly expressed genes.

## Limits

- One tissue, one cell type, one signature and the same 44 patients in every run.
- A small shift remains in uneven pairs (about -0.004, from -0.034).
- Removing reads makes the estimate smaller when samples are shallow. A paired
  estimate is therefore not comparable with one from different people.
- Reads are removed with a fixed random seed; another seed gives a slightly different
  estimate.

## Run it again

```bash
python validation/calibration/prepare.py data --cells 50 70 100 200 400 --min-cells 400 --seed 20261228
Rscript --vanilla validation/random-sets/simulate.R data replicates.tsv
python validation/random-sets/summarize2.py replicates.tsv results-2.json
```

About 45 minutes with 12 processes on an M4 Pro. The script of the first run is at
commit `55033c8`.

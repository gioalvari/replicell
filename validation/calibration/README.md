# How often is Replicell wrong?

> **About version 0.7.** Version 0.9 changed the verdict: see [verdict](../verdict/README.md).
> To repeat the numbers below, run the scripts at commit `2e9a0a4`.

**The main verdict rarely reports a difference that is not there, but it misses
many real ones when donors are few. The comparison with random genes is unreliable
when cases and controls have very different numbers of cells.**

We split 44 real patients with the same disease into two random groups, so any
difference found is an error. 2,000 repeats per scenario, with the rules fixed in
[PROTOCOL.md](PROTOCOL.md) before the run. All rates and their intervals are in
[results.json](results.json).

## When there is no difference

| Donors per group | Refused | Interval excludes zero (expected 5%) | Random-gene p ≤ 0.05 (expected 5%) |
|---|---:|---:|---:|
| 4 | 33% | 3.2% | 4.6% |
| 4, no age/sex adjustment | 0% | 2.1% | 5.8% |
| 6 | 8% | 2.8% | 5.1% |
| 10 | 0.2% | 3.4% | 5.6% |
| 20 | 0% | 3.2% | 4.1% |
| 6 against 20 | 0% | 4.3% | 5.4% |
| 6, small signature (60 genes) | 9% | 2.3% | 4.2% |
| 10, small signature (60 genes) | 0.2% | 3.3% | 4.2% |
| 10, 50 nuclei per donor | 0.4% | 3.1% | 4.8% |
| 10, 50 nuclei in cases and 200 in controls | 0.5% | 4.1% | **31.0%** |

A verdict of "supported" also needs the expected direction: 1.0% to 2.3% of
repeats, against an expected 2.5%.

By the protocol's rules, no scenario shows excess false alarms in the verdict, and
most are "too cautious". The random-gene check is as expected everywhere except the
last row, which is a **serious problem**.

With pooled cohorts the interval excluded zero in 0 of 2,000 repeats (3 cohorts of
6 per group) and in 1.2% (5 cohorts of 4): very cautious.

## When there is a difference

| Donors per group | Smaller difference (0.36) found | Larger difference (0.70) found |
|---|---:|---:|
| 4 | 4% | 14% |
| 6 | 9% | 35% |
| 10 | 22% | 74% |
| 20 | 54% | 99.7% |

The differences are average scores: we changed each gene by 0.25 and 0.5 log2
units, and the score shrinks changes in weakly expressed genes. For comparison, the
heart example measured 1.26. The intervals contained the average estimate in 96% to
98% of repeats, against an expected 95%.

## What this means for users

- **"Inconclusive" with 4 to 6 donors per group says very little.** It must not be
  read as a failed replication.
- **Do not rely on the random-gene check when cells per donor differ a lot between
  groups.** Here the difference was fourfold with only 50 nuclei on one side. We did
  not test where the problem starts.
- **The random-gene check did not lower false alarms.** Without a real difference,
  almost every "supported" result also passed it. It answers another question: are
  these genes different from others?

## Why the random-gene check fails

A follow-up decided after seeing the results (300 new repeats, no covariates) gave
32%, always on the same side. Random gene sets had an average difference of −0.03
instead of zero. The likely cause is that low counts pull expression values together
more strongly in the group with fewer nuclei. The shift is small but shared by all
genes, so it distorts a comparison between gene sets.

This was corrected in version 0.8: see [random-sets](../random-sets/README.md).

## Limits

- One tissue, one cell type, one protocol, and mostly one signature.
- The same 44 people are reused, most heavily with 20 per group and in the pooled
  scenarios.
- Cases and controls vary equally by construction. Bias from drugs or tissue
  handling is not simulated.
- The first run was stopped from outside after two scenarios, before any rate was
  computed. It was restarted from zero with the same seeds, saving each scenario.

## Run it again

From the repository root, after installing Replicell with the `anndata` extra and R
with edgeR and sandwich (downloads 978 MB on first use):

```bash
python validation/calibration/prepare.py calibration-data
Rscript --vanilla validation/calibration/simulate.R calibration-data replicates.tsv
python validation/calibration/summarize.py replicates.tsv results.json
```

The simulation takes about 45 minutes with 12 processes on an M4 Pro. If interrupted,
the same command resumes from the last finished scenario.

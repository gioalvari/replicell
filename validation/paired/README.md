# Paired mode on real longitudinal pairs

**Result: paired mode stays experimental.** False alarms on real biological pairs met
every limit (zero problems among 14 rates), and equalising reads prevented bias when
cell counts were uneven. However, when pairs were strongly uneven (50 against 200 cells),
a single random thinning introduced too much Monte Carlo noise: in 9% of null studies,
changing only the random seed flipped the verdict.

The protocol and graduation rules were committed in [PROTOCOL.md](PROTOCOL.md) before
running. Every number is in [results.json](results.json).

## Data

89 healthy adults from the Sound Life longitudinal cohort (Gong et al. 2025,
[doi:10.1038/s41586-025-09686-5](https://doi.org/10.1038/s41586-025-09686-5)), each with
two separate blood draws seven days apart (`Immune Variation Day 0` and `Day 7`, no
intervention) and at least 50 CD14-positive classical monocytes in each visit (88 pairs
have at least 400 in both). Signature: the 172-gene lupus monocyte signature from
`validation/blood/signature.tsv`.

Unflipped `Day 7 minus Day 0` across all 89 pairs: −0.037 (95% CI −0.123 to 0.049),
showing no systematic shift between visits.

## False alarms on real pairs

2,000 repeats per scenario, visits flipped at random per donor. Expected: 5% total, 2.5%
in each direction.

| Scenario | Equalised total (hi / lo) | Raw total (hi / lo) |
|---|---:|---:|
| 6 pairs, all cells | 5.1% (2.4 / 2.7%) | 5.3% (2.4 / 2.9%) |
| 10 pairs, all cells | 4.8% (2.0 / 2.8%) | 4.5% (1.8 / 2.7%) |
| 20 pairs, all cells | 5.4% (2.6 / 2.8%) | 5.4% (2.6 / 2.8%) |
| 40 pairs, all cells | 5.1% (2.2 / 2.9%) | 5.1% (2.3 / 2.8%) |
| 10 pairs, 50 vs 200 cells | 4.7% (2.2 / 2.6%) | 5.6% (3.8 / 1.8%) |
| 10 pairs, 50 vs 400 cells | 4.4% (1.6 / 2.8%) | 6.5% (**5.7** / 0.9%) |
| 10 pairs, 200 vs 400 cells | 4.3% (2.3 / 2.0%) | 4.3% (2.6 / 1.7%) |

With `pr_equalise()`, none of the 14 one-sided rates exceeded the protocol limits (zero
problems, zero serious problems). Without equalisation, 50 vs 400 cells pushed one-sided
false alarms to 5.7% (expected 2.5%).

## True differences found

| Effect (log2 units per gene) | 6 pairs | 10 pairs | 20 pairs |
|---|---:|---:|---:|
| 0.25 per gene, all cells | 68.5% | 90.8% | 99.9% |
| 0.5 per gene, all cells | 99.1% | 100.0% | 100.0% |
| 0.5 per gene, 50 vs 200 cells | — | 100.0% | — |

## Thinning-seed sensitivity

200 real 10-pair studies per setting, each refitted with 50 different random seeds in
`pr_equalise()`.

| Setting | Median SD / SE | 95th percentile SD / SE | Studies whose verdict flipped |
|---|---:|---:|---:|
| Null, all cells | 0.048 | 0.138 | 4.0% |
| Null, 50 vs 200 cells | **0.227** | 0.379 | **9.0%** |
| 0.5 per gene, all cells | 0.052 | 0.136 | 0.0% |
| 0.5 per gene, 50 vs 200 cells | **0.240** | 0.404 | 0.0% |

At real full depths (median ratio 1.23×), seed variation is small (about 5% of the SE).
With strongly uneven cell counts (50 vs 200), a single random thinning adds noise equal
to nearly a quarter of the SE and flips 9% of null verdicts across seeds—failing our
pre-committed graduation rule (`< 0.15` and `< 5%`).

## What this means

- Single-draw read thinning (`pr_equalise()`) failed the seed-stability rule under uneven
  cell counts.
- In a [follow-up protocol](PROTOCOL-2.md) on the same 89 real pairs (new seed `20261238`),
  we tested replacing `pr_equalise()` with the deterministic background-adjusted score
  (`wb_score`) already used for independent donors.

## Follow-up: deterministic `wb_score` (adopted)

Every number is in [results-2.json](results-2.json). Zero random thinning, zero discarded
reads, zero seed noise by construction.

| Scenario (2,000 repeats) | Total false alarms (hi / lo) |
|---|---:|
| 6 pairs, all cells | 5.4% (2.6 / 2.8%) |
| 10 pairs, all cells | 4.4% (1.7 / 2.7%) |
| 20 pairs, all cells | 5.2% (2.4 / 2.8%) |
| 40 pairs, all cells | 4.9% (2.2 / 2.7%) |
| 10 pairs, 50 vs 200 cells | 4.6% (2.3 / 2.3%) |
| 10 pairs, 50 vs 400 cells | 4.2% (2.0 / 2.2%) |
| 10 pairs, 200 vs 400 cells | 4.1% (2.2 / 1.9%) |

- **False alarms:** zero problems and zero serious problems among all 14 one-sided rates.
- **Detection:** average 94.0% across the 7 effect scenarios (vs 94.0% for equalised reads;
  difference −0.08 points). On `effect-1-10-cells-50-200`, the mean estimate rose from
  0.601 to 0.748 because no reads are discarded.
- **Adopted:** `stats/paired_score.R` now uses `wb_score` (no random thinning). Because
  this was a second-stage test on the same 89 blood pairs, paired mode has not yet been
  benchmarked on a second paired tissue.

## Run it again

To repeat the adopted `wb_score` check:

```bash
uv run --frozen --extra anndata python validation/paired/prepare.py DATA
Rscript --vanilla validation/paired/simulate-control.R DATA OUT 2000 12 20261238
```

To repeat the earlier `pr_equalise()` study, check out commit `587add9` and run
`validation/paired/simulate.R`.

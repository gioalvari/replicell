# Follow-up: deterministic background-adjusted score in paired mode

Written after seeing the results of the [first paired validation](PROTOCOL.md) and
committed in the repository before running.

## Why

In the first real-pair validation ([results.json](results.json)), paired mode kept false
alarms near 5% with `pr_equalise()`, but failed the seed-stability rule when cell counts
were strongly uneven (50 vs 200 cells): single-draw binomial thinning added Monte Carlo
noise equal to 23% of the standard error and flipped 9% of null verdicts across seeds.

For independent donors, version 0.9 already solves uneven-depth shifts deterministically
by subtracting expression-matched background genes (`wb_score`), with no random thinning
and no discarded reads. This follow-up tests whether using `wb_score` in paired mode
keeps false alarms within limits on the same 89 real longitudinal pairs, with zero seed
noise by construction.

## Test

Same 89 real longitudinal pairs (Gong et al. 2025, Sound Life Day 0 vs Day 7, CD14
classical monocytes, 172-gene lupus signature) and same 14 scenarios (7 null, 7 effect,
2,000 repeats each), new seed `20261238`. No random thinning: each donor's score is
`wb_score(m, UP, DOWN)` and the paired test is the one-sample *t* test on
`score(case) - score(control)`.

## Adoption rules

One-sided false alarms (`higher` and `lower`, expected 2.5% each, 14 rates across the 7
null scenarios): **problem** if the 95% Wilson interval lies above 2.5%; **serious
problem** if the rate is also above 3.75%.

Adopt `wb_score` for paired mode (replacing `pr_equalise()`) and graduate paired mode from
experimental only if:

1. **False alarms:** zero serious problems and at most 1 problem among the 14 rates;
2. **Detection:** average true differences found over the 7 effect scenarios does not drop
   by more than 2 points compared with the equalised fit in [results.json](results.json).

Because this follow-up uses the same 89 pairs after seeing the first validation, if it
passes, the report will disclose that it was a second-stage test on the same cohort. If it
fails, paired mode stays experimental and `pr_equalise()` is not replaced.

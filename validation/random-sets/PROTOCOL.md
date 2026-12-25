# Fixing the random-gene check: protocol

Written and committed before the confirmation run.

## Problem

The [calibration study](../calibration/README.md) found that the random-gene check
gives 31% false alarms, instead of 5%, with 50 nuclei per donor in cases and 200 in
controls.

## Cause and proposed fix

With fewer nuclei, all genes shift slightly in the same direction. The check divides
each difference by its standard error. That error is much smaller for random sets
than for a real signature, whose genes vary together, so the same shift looks large
for random sets only.

**Fix:** subtract the average difference of the 2,000 random sets from every set and
from the signature before dividing by the standard error. With balanced groups that
average is near zero and nothing should change. The estimate, interval and verdict
are not touched.

The fix was chosen on 400 development repeats, where false alarms fell from 32% to
3%. Thinning all donors to the same depth worked about as well but discards data.
Those repeats are not used below. A 12-repeat test checked only that the script
runs.

## Confirmation

New cell draws (seed 20261226) and new repeat seeds, 2,000 repeats per scenario, on
the same patients and signature as the calibration study. The old and new check are
computed on the same repeats. Age and sex are adjusted, except in paired designs.

| Scenario | Setting |
|---|---|
| No difference, nuclei in cases / controls, 10 donors per group | 50/50, 50/75, 50/100, 50/200, 50/400, 100/200, 200/400 |
| No difference, all nuclei | 6, 10, and 6 against 20 donors |
| No difference, all nuclei, half the reads removed in cases | 10 |
| No difference, 60 random genes of the signature, 50/200 | 10 |
| No difference, paired: two samples of the same donor | 10 pairs, 50/50 and 50/200 |
| True change of 1.0 log2 units per gene | 10 donors: all nuclei, 50/200, 200/50 |

Nuclei are drawn from donors with at least 400. Both directions are measured in
every scenario, so 50/200 also covers 200/50.

## Rules

A rate is a **problem** if its 95% Wilson interval lies above 5%, and a **serious
problem** if it is also above 7.5%.

The fix is adopted only if, without a true difference:

1. no scenario shows a serious problem in either direction; and
2. at most 2 of the 28 rates (14 scenarios, 2 directions) are a problem, since about
   one is expected by chance;

and, with a true difference and all nuclei, it detects at most 3 percentage points
less than the old check.

If it is not adopted, the check will be reported as unavailable when cells or depth
differ by more than the largest ratio at which the old check shows no problem.

All rates are published either way.

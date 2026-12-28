# Uneven cells: second protocol

Written and committed before the second confirmation run.

## Why there is a second one

The [first confirmation](PROTOCOL.md) did not adopt the fix: it worked in all 12
scenarios with different people but gave 8.2% false alarms in one direction in pairs
with 50 against 200 nuclei ([results](results.json)). Its fallback, switching the
check off for any imbalance at which the old check fails, would switch it off almost
always. We depart from that rule, after seeing the results, and test narrower claims
on new data.

Looking further, we also found that in the same pairs the **main verdict** gave 22%
false alarms.

## What is tested

- **A. Different people, random-gene check:** subtract the average shift of the
  random sets, as in the first protocol.
- **B. Pairs, main verdict:** within each pair, remove reads at random from the
  deeper sample until both have the same total, then analyse as before.
- **C. Pairs, random-gene check:** run it on the equalised reads with the shift
  subtracted, but only when neither cells nor reads are flagged as uneven (ratio of
  medians below 1.5 and no sample under 50 cells). Otherwise report it as unavailable.

The verdict between different people is not changed. Housekeeping genes and thinning
to the poorest sample were tried in development; the first left 14% to 16% false
alarms, the second detected fewer true differences when all nuclei were used.
Development suggests about 6% for B with 50 against 200, slightly above 5%.

## Confirmation

2,000 repeats per scenario, 10 per group or 10 pairs, new cell draws (seed 20261228)
and new repeat seeds. Same patients and signature as before.

| Scenario | Nuclei in cases / controls |
|---|---|
| Different people, no difference | 50/70, 50/200, 50/400, 200/400, all, all with half the reads in cases, 50/200 with a 60-gene signature |
| Different people, true change of 1.0 log2 units per gene | all, 50/200 |
| Pairs from the same donor, no difference | 50/50, 50/70, 50/100, 50/200, 200/400 |
| Pairs with large variation (two different people), no difference | 50/50, 50/200 |
| The same, true change of 1.0 | 50/50, 50/200 |

Pairs from the same donor are the strictest case: they differ only by which nuclei
were drawn. Real pairs lie between the two kinds.

## Rules

**Problem:** the 95% Wilson interval lies above 5%. **Serious problem:** also above
7.5%. A, B and C are judged separately.

- **A** is adopted if no rate is a serious problem, at most 2 of 14 (7 scenarios, 2
  directions) are a problem, and detection with all nuclei falls by at most 3 points.
- **B** is adopted if false alarms (either direction) are not a serious problem in
  any of the 7 paired scenarios, and detection with 50/50 falls by at most 3 points.
  A smaller excess is accepted but will be reported.
- **C** is adopted if, with 50/50 and 50/70 from the same donor and 50/50 with large
  variation, no rate is a serious problem and at most 1 of 6 is a problem.

If A fails, the check is reported as unavailable whenever the groups are flagged. If
B fails, paired runs flagged as uneven keep the warning that the verdict is not
reliable. If C fails, pairs get no random-gene check. There will be no third set of
rules for this release.

All rates are published either way.

# A less cautious verdict: protocol

Written and committed before the confirmation run.

## Why

The [comparison with other methods](../methods/README.md) found two defects in the
verdict for groups of different people (version 0.8):

1. With few donors it is too cautious. False alarms are 2% to 4% instead of 5%, so it
   misses differences that an equally strict test would find.
2. When one group has far fewer nuclei, it leans one way: 4.5% false "lower" results
   with 50 against 200 nuclei, instead of 2.5%.

## What changes

- **Interval.** HC2 standard errors with Satterthwaite degrees of freedom (Bell and
  McCaffrey, 2002) replace HC3 standard errors with residual degrees of freedom. Both
  allow for groups that vary by different amounts; HC3 overcorrects in small samples.
- **Score.** For each donor we subtract the same difference computed on background
  genes of similar expression. Uneven nuclei or reads move those genes too, so the
  shift cancels. The estimate now means "more than similar genes" and changes slightly.

Paired analyses do not change. The random-gene check uses the new score and interval.

Both changes were chosen in development, on the same patients with other random
draws (600 repeats per scenario). We also tried ordinary least squares, which gave too
many false alarms when the smaller group varied more, and HC2 with residual degrees of
freedom, which had a milder form of the same problem. The confirmation uses new draws
but the same tissue. A second tissue will be tested separately.

## Confirmation

2,000 repeats per scenario. Real DCM patients are split at random, so there is no true
difference unless we add one. New nuclei draws (seed 20261230) and new repeat seeds
(20261231). Both versions analyse the same repeats. Unless stated: 10 per group, all
nuclei, no covariates.

No difference, 17 scenarios:

- 4, 6, 10 and 20 per group
- 4, 6 and 10 per group, adjusted for age and sex
- 6 against 20, with and without age and sex
- 6 against 20, with the smaller group more variable: each of its donors gets a random
  shift (SD 0.6 score units); which group is called "cases" is drawn at random
- 50/200, 50/400 and 200/400 nuclei in cases/controls; 50/200 adjusted for age and sex
- half the reads in cases
- 50/200 with a 60-gene signature; all nuclei with a 60-gene signature

A true difference, 11 scenarios:

- 0.5 and 1.0 log2 units per gene, with 4, 6, 10 and 20 per group (the 8 main ones)
- 1.0 with 6 per group, adjusted for age and sex
- 1.0 with 50/200 nuclei, in the expected and in the opposite direction

## Rules

"Higher" and "lower" results are counted separately; each should be wrong 2.5% of the
time. **Problem:** the 95% Wilson interval of the rate lies above 2.5%. **Serious
problem:** the rate itself is also above 3.75%. For the random-gene check the same
limits are 5% and 7.5%.

The new version is adopted only if all of these hold:

1. Verdict: no serious problem, and at most 3 problems among the 34 rates.
2. The share of true differences found, averaged over the 8 main scenarios, rises by at
   least 3 points.
3. Random-gene check: no serious problem, at most 3 problems among 34 rates, and its
   average detection over the same 8 scenarios falls by at most 3 points.

If any fails, the software keeps the 0.8 method. There will be no second set of rules
for this release. All rates are published either way.

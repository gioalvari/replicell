# Version 0.9 on a second tissue: protocol

Written and committed before the run.

## Why

The 0.9 verdict was developed and confirmed on heart fibroblast nuclei. Its error rates
could depend on that tissue. Here the same test is repeated on blood monocytes, which
this project has never used. Nothing in the method is changed or tuned.

## Data

| Group | Source (CELLxGENE version) | People | Cells |
| --- | --- | --- | --- |
| Healthy adults | Gong et al. 2025, Human Immune Health Atlas (`61da72ba…`) | 92 | CD14 monocytes, 10x 3' v3 |
| Women with lupus | Perez et al. 2022 (`c55dc602…`), disease state "managed" | 132 | classical monocytes, 10x 3' v2 |

These are whole cells, not nuclei, from other laboratories. The lupus group should be the
harder one: patients differ a lot in interferon genes, which rise and fall together.

**Signature.** Lupus against healthy women in processing cohort 4 of Perez et al., the
only batch with many of both; edgeR adjusted for age and ancestry, FDR below 5%, change
of at least 1.5 times, genes measured in both studies: 130 up, 42 down
([signature.tsv](signature.tsv)). These thresholds were set once. Some lupus patients
helped to choose the genes, but this cannot create false alarms: the people compared
below are all patients, split at random.

**What was seen before this commit:** donor and cell counts, the signature, and a short
technical trial (12 repeats per scenario, other seeds) checked only for errors and run
time. No error rate was looked at.

## Test

The [28 scenarios of the 0.9 confirmation](../verdict/PROTOCOL.md), unchanged, in each of
the two groups: 2,000 repeats per scenario, 0.8 and 0.9 on the same repeats. New cell
draws (seed 20261232) and repeat seeds (40261233). People are split at random, so there
is no true difference unless we add one. Two details differ from the heart:

- "adjusted" means age and sex for healthy adults, age and ancestry (Asian or European)
  for lupus, because that group is all women;
- the scenarios with 50, 200 or 400 cells use the 92 and 129 people with at least 400.

## Rules

Same limits as before, applied to each group. **Problem:** the 95% Wilson interval of a
false-alarm rate lies above the expected 2.5% (5% for the random-gene check). **Serious
problem:** the rate itself is also above 3.75% (7.5%).

Version 0.9 is confirmed in a group if:

1. verdict: no serious problem and at most 3 problems among 34 rates;
2. random-gene check: the same;
3. it finds, on average over the 8 main scenarios, more true differences than 0.8.

It is confirmed on this tissue only if both groups pass. All rates are published either
way. If it fails, the README and the report will say so, and any correction will be a
separate piece of work with its own protocol and new data.

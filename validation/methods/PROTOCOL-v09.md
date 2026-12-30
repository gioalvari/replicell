# Replicell v0.9 against existing methods: protocol

Written and committed in the repository before running.

## Why

The [first comparison](PROTOCOL.md) tested version 0.8 (raw score, HC3 interval, residual
df) against existing methods. Version 0.9 replaced HC3 with HC2 and Satterthwaite degrees
of freedom and subtracted expression-matched background genes from the score. Here we
repeat the exact same comparison on version 0.9, with a fresh random seed.

## Data and scenarios

Same 44 dilated cardiomyopathy adults, 687-gene heart signature, prepared nucleus scores
and 13 scenarios as in [PROTOCOL.md](PROTOCOL.md):

| Scenario | Donors per group |
|---|---|
| No difference | 4, 6, 10, 20 |
| No difference, 50 nuclei in cases and 200 in controls | 10 |
| True difference of 0.25 and 0.5 log2 units per gene (0.5 and 1.0 up-minus-down) | 4, 6, 10, 20 |

2,000 repeats per scenario, new seed `20261235`. No covariates.

## Methods and rules

Same eight methods, measures and reading rules as in [PROTOCOL.md](PROTOCOL.md), except
that:

- `replicell` is the shipped version 0.9 verdict (background-adjusted score, HC2 standard
  errors, Satterthwaite degrees of freedom);
- `ordinary_t` applies an ordinary two-sample *t* test to the same version 0.9 score;
- `replicell_random` uses the version 0.9 random-gene check (`control` subtracted).

In addition to total two-sided false alarms (expected 5%), we report the separate
higher/lower false-alarm rates (expected 2.5% each) for `null-10-cells-50-vs-200`, to
check whether uneven nuclei still push any method to one side.

All rates are published whatever the outcome.

**What was seen before this commit:** a 12-repeat technical pilot with seed 1 checked only
for runtime and errors; no error rates were inspected.

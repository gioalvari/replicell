# Workbench power planning — prospective simulation check

**Historical record of versions 0.3 to 0.8**, which used HC3. Since 0.9 the analysis uses
HC2 with Satterthwaite degrees of freedom, and planning uses the same degrees of freedom.

Replicell v0.3. Script: `stats/validate_workbench_power.R`. Run:

```
../replicell-r/env/bin/Rscript --vanilla stats/validate_workbench_power.R [DONORS_TSV] [REPS]
```

Defaults: `workbench/public/demo/donors.tsv` (public synthetic demo design),
20,000 replicates per cell (minimum 10,000), seed 20261222. Runtime under 1 s.
Only the design (group and numeric adjustment columns) is read; no expression,
score or observed effect is used, and only aggregate rates are printed.

## What is checked

The robustness contract plans power from the design only: under homoskedastic
Gaussian errors with fixed design X (intercept, case indicator, adjustments),
`s = sqrt([(X'X)^-1]case,case)`, `df = n - p`, two-sided noncentral t with
noncentrality `d / s`, alpha 0.05; `mde80` is the positive `d` giving 0.80.

The script simulates `y = d * case + e` (adjustment coefficients 0 without
loss of generality for OLS t statistics, which are invariant to them) with the
same fixed X, fits OLS for all replicates at once, and records two-sided
rejection at the same critical value `qt(0.975, df)` using

- conventional OLS standard errors (the quantity the analytic formula models);
- HC3 standard errors with the same t reference (the workbench primary test).

Scenarios:

- **Homoskedastic:** `e ~ N(0, 1)`.
- **Heteroskedastic stress:** control-group error variance 3 times the case
  group's, rescaled so the donor-average variance is 1 (SD 0.722 case,
  1.251 control on the demo). Larger variance in the smaller group is the
  configuration in which the conventional t test tends to over-reject.

The vectorised OLS/HC3 algebra is checked against `lm` and
`sandwich::vcovHC(type = "HC3")` (tolerance 1e-8) before simulating.

## Results (demo design: 13 case, 11 control, age; p = 3, df = 21, s = 0.4248)

Rejection proportions, 20,000 replicates each; Monte Carlo SE at most 0.0035
(binomial, sqrt(p(1-p)/reps)); z compares homoskedastic OLS with the analytic
value in MC SE units.

| d (residual SD) | Analytic | Homosk. OLS | Homosk. HC3 | Stress OLS | Stress HC3 | z (homosk. OLS) |
|---|---:|---:|---:|---:|---:|---:|
| 0 (size) | 0.0500 | 0.0514 | 0.0398 | 0.0651 | 0.0433 | 0.91 |
| 0.2 | 0.0735 | 0.0713 | 0.0562 | 0.0916 | 0.0609 | -1.18 |
| 0.5 | 0.2025 | 0.2034 | 0.1678 | 0.2207 | 0.1633 | 0.30 |
| 0.8 | 0.4354 | 0.4365 | 0.3777 | 0.4460 | 0.3482 | 0.30 |
| MDE80 = 1.248 | 0.8000 | 0.7981 | 0.7394 | 0.7936 | 0.6984 | -0.67 |

R 4.5.3, sandwich 3.1.3.

## Interpretation

- Under the stated assumptions the analytic noncentral t values agree with the
  simulated conventional OLS test within Monte Carlo error (|z| ≤ 1.2).
- The workbench primary uses HC3 with a t reference. On this small design HC3
  is conservative: size ≈ 0.040 and power about 3–6 percentage points lower
  than analytic (0.74 vs 0.80 at the planned MDE80). Planning numbers should
  therefore be read as optimistic for the HC3 test, not as its power.
- Under the heteroskedastic stress, conventional OLS over-rejects (size 0.065)
  while HC3 stays near or below nominal (0.043) but loses further power (0.70
  at MDE80).

## Assumptions and limitations

- Fixed design taken as known; independent donors; Gaussian errors; effect
  expressed in residual (error) SD units of the score, which in practice is
  unknown before data collection. A different design gives different numbers;
  rerun with its `donors.tsv`.
- Only one heteroskedastic configuration is examined; other variance
  patterns (covariate-dependent, heavier tails, outliers, TMM/score noise)
  can behave differently. No claim of HC3 calibration in general.
- These are prospective design properties, not observed or post hoc power,
  and say nothing about any real dataset's effect.
- Monte Carlo uncertainty only covers simulation noise, not uncertainty in
  the assumptions.

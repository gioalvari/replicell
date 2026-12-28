# Specificity and balance diagnostics (v0.9)

Every new run carries a `diagnostics` object. It never changes the estimate,
interval, p-value or verdict. Older saved runs do not have it.

## Why

"Supported" means the score differs between groups in the expected direction.
It does not say that the signature does so more than other genes. In the
T2D case study, 14-18% of random gene sets would also have been "supported",
although none reached the effect of the real signature.

## Object

```json
{
  "version": 2,
  "specificity": {
    "status": "ok", "call": "specific", "n_sets": 2000, "p_value": 0.0005,
    "null_mean": 0.03, "null_low": -0.11, "null_high": 0.17,
    "null_supported_rate": 0.18
  },
  "balance": {
    "depth": {
      "case_median": 5000000, "control_median": 9000000, "ratio": 0.56,
      "low_donors": null, "flag": true,
      "adjusted": {"status": "ok", "estimate": 1.14, "ci_low": 0.55, "ci_high": 1.73}
    },
    "cells": null
  }
}
```

Location: single and paired results `result.diagnostics`; several cohorts
`result.studies[i].diagnostics`; saved runs at the top level of the record.

### `specificity`: compared with random gene sets

- 2,000 random sets with the same number of up and down genes, drawn without
  replacement from measured genes outside the signature and matched on average
  expression (up to 20 equal-size bins, about 50 genes or more each). The seed is
  fixed, so equal inputs give equal output.
- Each set goes through the same model. The average estimate of the random sets
  (`null_mean`) is subtracted from every set and from the signature before dividing
  by the standard error, because uneven cells shift all sets alike. Between
  people, since 0.9, the score of similar background genes is subtracted from every set
  as it is from the signature, so little shift remains. `p_value` is the share, with a +1
  correction, of sets whose t statistic is at least as far in the expected
  direction as the signature's. The smallest possible value is 1/2001.
- `call`: `specific` if `p_value <= 0.05`, else `not_specific`; `unavailable`
  when any bin has fewer than twice the matched genes needed. Then `status` is
  `unavailable` and all numbers except `n_sets` are null.
- `null_low`/`null_high`: middle 95% of random-set **estimates**.
  `null_supported_rate`: share of random sets whose 95% interval lies wholly on
  the expected side.
- The p-value resamples genes, not people. Random genes are less correlated
  with each other than genes in a real programme, so it can be too small. Read
  it as a descriptive check, not as a second confirmatory test.
- Small simulation without any group effect (200 datasets, 6 v 6 donors, 600
  genes): `p_value <= 0.05` in 6% with independent genes and 3.5% with a
  correlated signature. This is a sanity check, not a calibration study.
- In paired designs the check is `unavailable` when cells or depth are flagged as
  uneven: it was still too often wrong there.
- Version 1 (Replicell 0.7) did not subtract the shift and gave up to 43% false
  alarms with uneven cells. Those runs stay readable and show a warning. See
  [validation/random-sets](../validation/random-sets/README.md).

### `balance`: cells and sequencing depth per donor

- `depth`: pseudobulk counts per donor, before reads are equalised in paired
  designs. `cells`: cells per donor, known only for
  AnnData/H5AD input, otherwise null.
- `ratio` = case median / control median. `low_donors` = donors (samples in a
  paired design) with fewer than 50 cells; null for depth.
- `flag` is true when the ratio is at least 1.5 or at most 1/1.5, or any donor
  has fewer than 50 cells. These cut-offs are product policy, not statistical
  thresholds.
- `adjusted`: the primary model plus log(cells) or log(depth) as one extra
  covariate. `status`: `ok`, `unavailable` (cannot be fitted) or
  `not_applicable` (paired designs). Numbers are null unless `ok`.
- Fewer cells can be a consequence of the disease. The adjusted estimate is a
  sensitivity check, not a better estimate.

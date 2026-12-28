# Multi-cohort synthesis (v0.5)

v0.5 runs one prespecified case-minus-control contrast in several independent
cohorts and combines the per-study estimates with a random-effects model. Each
cohort is a portable v0.4 study ([portable.md](portable.md)). It is CLI and SDK
only; the web workbench does not expose it.

Nothing here reports real melanoma (or any other real) results. The demo uses
synthetic data only.

## Quick start

Use the [local wheel](portable.md#install-local-wheel) and a separate Rscript
installation with edgeR and sandwich. Since v0.6, the [H5AD Workbench](h5ad-contract.md)
also supports independent cohorts. For an example of
why an audit may stop before fitting, see [melanoma](melanoma-feasibility.md).

```bash
replicell init-many demo          # five synthetic studies + demo/multicohort.yaml
cd demo
replicell audit-many              # MANIFEST defaults to multicohort.yaml
# read the audit, then copy the protocol hash it prints
read -r digest
replicell run-many --lock "$digest" --confirm --output results-1
# optional: --rscript /path/to/Rscript
```

`audit-many [MANIFEST]` validates the manifest and every referenced v0.4
config, and prints the protocol SHA-256. `run-many [MANIFEST] --lock HEX
--confirm --output NEWDIR` refuses to run unless the hash still matches,
`--confirm` is given and `NEWDIR` does not exist yet.

Python SDK (top-level imports):

```python
from replicell import audit_many, run_many

audit = audit_many("multicohort.yaml")
result = run_many(
    "multicohort.yaml",
    protocol_sha256="<HEX from the audit>",
    confirmed=True,
    output="results-1",
    rscript=None,  # or a path to Rscript
)
```

## Manifest

Keys are strict: unknown or missing keys stop the audit.

```yaml
version: 1
title: Synthetic two-cohort comparison
contrast: case minus control
independence: reviewed     # reviewed | unknown | overlap
comparability: reviewed    # reviewed | unknown
studies:
  - label: cohort-a        # unique lowercase slug
    config: cohort-a/replicell.yaml   # path relative to the manifest, v0.4 YAML
  - label: cohort-b
    config: cohort-b/replicell.yaml
```

Between 2 and 30 studies are allowed.

## What you must review yourself

Replicell does **not** verify that the cohorts are independent or comparable.
`independence` and `comparability` record your own judgement; `unknown` and
`overlap` block the run. Before setting `reviewed`,
check against each study's source (not only its processed files):

- provenance, including nested or reused cohorts and shared donors, sites or
  sources;
- outcome and cell-type definitions;
- case/control coding;
- feature units and normalisation;
- covariate encodings and units;
- preprocessing pipeline;
- disease stage and treatment status.

## What stops a run

The run stops (no silent exclusion of a study) when:

- two studies collide on donor IDs (even if these were local codes);
- the signed feature sets differ, including the subset actually measured, the
  cell type, the direction of the contrast, or the ordered covariate list.

A partial proxy feature set is accepted only if it is identical across all
studies.

## How the run works

1. Each study gets a fresh fit using the v0.4 analysis method in memory.
   Existing runs and history are never modified.
2. Per-study estimates and robust (HC2) standard errors are pooled according to
   the number of studies *k*:

| k | Output |
|---|--------|
| 2 | Side-by-side estimates only; no pooled estimate |
| ≥ 3 | Paule–Mandel τ², pooled estimate with modified Knapp–Hartung SE (scale factor max(1, q)) and *t* with k−1 df; Cochran's Q and I² |
| ≥ 4 | Leave-one-cohort-out: full re-estimation without each study |
| ≥ 5 | Approximate 95% prediction interval: *t*(k−2) · √(τ² + adjusted SE²) |

These thresholds are product policies chosen for caution, not statistical
laws.

## Outputs

`NEWDIR/` contains an offline HTML report plus:

- `forest.svg` – forest plot;
- `summary.json` – cohort summaries, protocol hash, pooled results, caveats;
- `estimates.csv` – per-study estimates and SEs;
- `leave-one-out.csv` – one row per omission when k ≥ 4, header only otherwise;
- `SHA256SUMS` – hashes of the other output files.

## Interpretation limits

- With few studies τ² is poorly estimated and intervals can be wide or
  unstable; read small-k results as descriptive.
- Per-study variances come from HC2 sandwich estimates and are treated as
  known; this is an approximation.
- A significant pooled estimate does not show that the effect generalises to
  other populations; look at τ², I² and the prediction interval.
- Do not combine the four archive case studies (T2D, IPF, AD, CRC in
  [multicase.md](multicase.md)): they test different signatures and contrasts.

## References

- Paule RC, Mandel J. Consensus values and weighting factors. *J Res Natl Bur
  Stand.* 1982;87(5):377–385.
- Knapp G, Hartung J. Improved tests for a random effects meta-regression with
  a single covariate. *Stat Med.* 2003;22(17):2693–2710.
- Röver C, Knapp G, Friede T. Hartung-Knapp-Sidik-Jonkman approach and its
  modification for random-effects meta-analysis with few studies. *BMC Med Res
  Methodol.* 2015;15:99.
- Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of random-effects
  meta-analysis. *J R Stat Soc A.* 2009;172(1):137–159.
- Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis. *Stat
  Med.* 2002;21(11):1539–1558.
- Long JS, Ervin LH. Using heteroscedasticity consistent standard errors in the
  linear regression model. *Am Stat.* 2000;54(3):217–224.

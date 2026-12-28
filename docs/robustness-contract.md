# Workbench v0.3 · robustness contract

Only new independent-donor runs. Keep v0.2 primary method, run path and all
four archived analyses intact. Change the audit method version so old locks
cannot silently authorize the expanded analysis. Old stored runs still display
and export, without invented diagnostics. No alternative can replace a primary.

Add an optional `robustness` field to the run JSON, never the audit. Every new
successful fit from the real engine must have it. Strings below are literals;
other values denote types. The object has exactly these keys:

```
{
  version: 1,
  variants: [{kind: "unadjusted" | "omit", index: integer,
              status: "ok" | "unavailable", estimate: number|null,
              ci_low: number|null, ci_high: number|null}],
  loo: {status: "complete" | "partial" | "unavailable" | "budget",
        total: integer, valid: integer, flips: integer,
        min: number|null, max: number|null},
  planning: {mde80: number, power_small: number, power_medium: number,
             power_large: number}
}
```

## Estimation

Let k be the number of adjustment terms. No variants if k=0. Otherwise first
fit group-only (`unadjusted`, index 0); if k>=2 then omit each adjustment in
turn (`omit`, indices 1..k in input order). Same donors and TMM, HC2 and t
interval as primary; preserve order. Non-estimable variants have all three
numbers null. No sensitivity p-value, model selection or pooled verdict.

Leave out each donor once and recompute TMM on retained libraries, score and
the original design. Keep fit guards (allow three per arm after omission;
require residual df>=3). Do not export donor-level estimates or labels. `total`
is n, `valid` counts estimable deletions, `flips` counts strictly opposite
sign to the primary among valid fits. `min`/`max` are extrema of valid point
estimates, NOT an interval; both null if none. Status `complete` iff all
estimable, `partial` if some, `unavailable` if none. Skip LOO and use `budget`
(valid=flips=0, null bounds) if genes × n × n > 60,000,000. Never subsample.

Planning uses **design only**, not observed effects. Under homoskedastic
Gaussian errors with fixed design X, s=sqrt([(X'X)^-1]case,case), df=Satterthwaite df of the analysis;
use a two-sided noncentral t (alpha .05, noncentrality=d/s) to give power
at d=0.2/0.5/0.8 residual SD and the positive d for 80% power. No guarantee
for the robust analysis; no post hoc observed power. Relate uncertainty, mapping and stability
to possible next checks, not diagnoses of why a result occurred.

## Private Python ↔ R interface

Keep `stats/workbench.R INPUT_DIR OUTPUT_TSV` and primary TSV unchanged.
The Python bridge requests diagnostics via a third positional argument
`ROBUSTNESS_TSV`, inside the same temporary directory. This second file is
strict tab-separated, exact header `kind index status a b c d e` (tabs).
All numeric fields use 17 significant digits, unavailable/unused = literal NA.

1. One row per variant: kind/index/status per JSON; a,b,c = estimate,ci_low,
   ci_high; d,e unused.
2. `loo 0 STATUS TOTAL VALID FLIPS MIN MAX`.
3. `planning 0 ok MDE80 POWER_SMALL POWER_MEDIUM POWER_LARGE NA`.

Python `replicell.workbench.robustness.parse_robustness(text, audit, estimate)`
returns the exact object or raises safe ValueError. `valid_robustness(value,
audit,estimate)` returns bool with cross-field checks. Engine errors fail
closed; no missing sidecar on new runs. History and API keep old data readable.

## Acceptance

Independent numerical verification on the fixed synthetic demo; test no, one
and multiple covariates, invalid/non-estimable and budget cases. Check archive
hashes, demo primary invariance, old history, print, CSV, JSON, keyboard/mobile
and runtime without external requests. The previous display of primary CI and
verdict must stay distinct. No new dependency, no cloud, no patient exports.

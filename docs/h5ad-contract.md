# Workbench v0.6: trusted local H5AD, research use only

The operator chooses one folder at launch (`--h5ad-dir`, optional). It is a
read-only source shared across projects during this server session, **not** a
security boundary between users. Only direct `.h5ad` files; no path input
from HTTP. The browser submits the shared signature TSV/CSV as text. Use only
trusted, non-identifying filenames, headings and study labels. No file uploads,
no user data in browser storage or logs. New flow is ephemeral: export before
switching. Existing single-study form, API and history remain unchanged.

## JSON routes

All use POST, existing same-origin, JSON, X-Replicell: local and optional
X-Replicell-Project checks. No CORS or CSP expansion. Errors: existing detail
shape, safe messages; 409 stale digest, 422 incompatible, 429 busy.

- `/api/h5ad/list` `{}` → `{enabled:boolean, available:boolean, files:[{id,name,size}]}`.
  `available` means optional AnnData installed. `id` is opaque and only valid
  until the file changes or the server restarts. No paths.
- `/api/h5ad/inspect` `{id}` → `{n_obs,n_vars,obs_keys:string[],layers:[{name,n_vars,var_keys:string[]}]}`.
  No cell or donor values. Enter exact, case-sensitive population and group
  values manually. Choose an explicit layer, never infer that X is raw.
- `/api/h5ad/audit` and `/api/h5ad/run` share the following request:

```json
{
  "title":"Example", "contrast":"Disease minus healthy", "expected":"positive",
  "cell_type":"beta", "design":"independent", "signature":"gene\tdirection\n...",
  "independence":"reviewed", "comparability":"reviewed",
  "studies":[{"id":"opaque", "label":"cohort-a", "layer":"raw.X", "gene_key":null,
              "donor":"donor_id", "group":"diagnosis", "case":"T2D", "control":"ND",
              "cell_type_key":"cell_type", "covariates":["age"]}]
}
```

Strict keys. `expected`: positive/negative. For `independent`, 1–30 distinct
files, between-donor comparison. For `paired`, exactly one file, no covariates,
6–100 complete pairs; define one within-donor contrast (e.g. post minus pre).
For either, no third group in selected population. Both declarations required:
independence = reviewed/unknown/overlap (independence **between people** and
from discovery); comparability = reviewed/unknown (matched measurement, units,
coding, no known confounding with batch). Default unknown. Anything other than
reviewed blocks execution. `label` unique per file, `[a-z][a-z0-9-]{0,39}`.

Audit response: `{kind,protocol_sha256,blockers:string[],studies:[{label,
n_case,n_control,n_up,n_down,signature_total,warnings:string[]}]}`. Extra
aggregate fields allowed. kind = `single`, `multi` or `paired`; for pairs
n_case = n_control = number of pairs, not independent observations. Bind the
outer digest to canonical request, selected project, and inner audit digest,
not just filenames. Rebuild audit from source on run. Do not cache user data.

Run adds `confirmed:true` and `protocol_sha256` to the same request. Returns
`{kind,protocol_sha256,result,files}`. `files` maps safe filenames to plain
UTF-8 text. Never inject HTML into the UI. Offer browser Blob downloads, no
client paths or executable content. Single: aggregate SDK record and
`result.json`, `summary.csv`. Multi: v0.5 summary and v0.5 `export_texts`
(HTML, SVG, JSON, CSVs), no history writes. `result.studies` contains
`label,n_case,n_control,estimate,ci_low,ci_high` and more. `result.pooled`
is null for two cohorts, else includes `estimate,ci_low,ci_high,i2_percent,
tau2,pred_low,pred_high` (prediction fields nullable). Single and paired
both include `estimate,se,ci_low,ci_high,df,p_value,verdict`. Paired adds
`n_pairs,sign_p_value,loo_min,loo_max,loo_flips` with `result.json` and
`summary.csv`. Within each pair, reads are removed at random (fixed seed) from the
deeper sample until both have the same total. Inference is a two-sided one-sample t test on paired score
differences; sign test and re-normalised omissions are descriptive.

The outer browser lock is separate from the analysis method's inner digest
in the exported files. These hashes do not certify original raw counts,
biological independence, or patient eligibility.

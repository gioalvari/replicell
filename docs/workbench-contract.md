# Local workbench v0.2 — integration contract

Research only. One run tests one externally defined directional expression
signature in two independent groups of donor pseudobulks for one cell type.
No paired/repeated subjects, compositional tests, gene-wise tests or H5AD in
this import path. The four archived study pages are read-only examples. They
are not user-run analyses. User runs are exploratory, not preregistrations.

## Wire format

Same-origin loopback only. API requests and responses are JSON. Reject requests
over 32 MiB. POSTs require `Content-Type: application/json`, header
`X-Replicell: local` and exact same-origin Origin. No remote data or filenames.
Errors: `{ "detail": "safe readable message" }`, HTTP 400/413/422 for invalid
inputs, 409 for lock mismatch, 503 for unavailable engine or invalid fit.

`GET /api/status` → `{engine_ready:boolean,archive_ready:boolean}`.
`/archive/Replicell.html` and `/archive/T2D.html` (GET) serve only these two
existing local HTML files. The four deep links end `#study/t2d`, `#study/ipf`,
`#study/ad`, `#study/crc`. If missing, explain rather than fabricate results.

`POST /api/audit` body `{"counts":string,"donors":string,"signature":string,
"title":string,"cell_type":string,"expected":"positive"|"negative"}`.
Use the exact file texts (UTF-8, CSV or TSV, optional BOM). No raw donor
identifiers in errors, results, history, downloads or logs. Title and cell type
are public report labels, 1–100 and 1–80 printable characters respectively.

- Counts: `gene` then unique donor columns. Rows are unique gene IDs; raw
  nonnegative integer counts only, each donor library positive. Require a
  background of at least 100 genes outside the mapped signature, not a matrix
  restricted to the signature. Warn below 1,000 background genes.
- Donors: `donor,group` with optional additional finite numeric adjustment
  columns (0–5). Every additional column is included as a main effect. One
  row per donor; exact key bijection to counts. Group values `case` or
  `control`, at least 4 donors each. No blank cells. No categorical encoding
  or imputation. Max 200 donors, 60000 genes, 4000000 count entries.
- Signature: `gene,direction` unique IDs, `up` or `down`. Exact case-sensitive
  matching only; both arms must map. Partial matches visible before locking;
  no imputation or selection by disease signal. Reject rank-deficient designs,
  donor leverage ≥ 0.99, fewer than 3 residual df. Require nondegenerate
  scores to fit; retain zero-total genes in scoring, not in TMM fitting.

Audit → `{title,cell_type,expected,n_case,n_control,n_genes,n_up,n_down,
signature_total,missing_genes:string[],covariates:string[],df,warnings:string[],
protocol_sha256}`. n_up and n_down count mapped genes. Digest binds inputs,
settings and method version. Audit computes no outcome contrasts.

`POST /api/run` same body plus `protocol_sha256` from audit and `confirmed:true`.
Explicitly confirm independent donors, an external signature and coverage.
Revalidate and compare the lock on server before fit. Edits invalidate client
audit. Response = flat audit fields plus `{id,created_utc,estimate,se,df,
ci_low,ci_high,p_value,verdict,r_version,edger_version,sandwich_version}`.
`verdict` is `supported`, `opposite`, or `inconclusive`, per two-sided nominal
95% CI excluding zero on expected side, opposite side, or including zero.
New runs (v0.3) also carry an additional `robustness` object defined in
[robustness-contract.md](robustness-contract.md); it never replaces or alters
the fields above, and older v0.2 records without it stay valid and readable.
`GET /api/runs` → array of these full records, most recent first, latest 50.
Store aggregates only. Downloads: client-side JSON and CSV and print to PDF.
No untrusted HTML. No cloud. Avoid storing imported data in the browser.

## Internal boundaries

`replicell.workbench.inputs.prepare(payload: dict) -> Prepared` with `.audit`
(plain dict), `.write(directory: Path)` writing private normalized `counts.tsv`
(gene then D001 etc), `donors.tsv` (donor,group, then cov1...covK, ordered as
counts), `signature.tsv` (gene,direction, only mapped). Pseudonyms for genes
G000001 etc shared between counts and signature. Do not write original IDs.
Raise `ValueError` with input-independent messages for user errors.

`replicell.workbench.engine.fit(prepared, rscript: Path) -> dict` returns only
estimate, se, df, ci_low, ci_high, p_value, verdict and three version strings.
`engine.ready(rscript: Path) -> bool`. Controlled `RuntimeError` on failed fits.
`Rscript --vanilla stats/workbench.R INPUT_DIR OUTPUT_TSV` uses existing
`stats/R/score.R` TMM log2 CPM prior 2, mean(up) minus mean(down), OLS with
intercept, case minus control and all adjustment terms; HC2, Satterthwaite t df (v0.9;
HC3 and residual df before). The score is relative to similar background genes.
Output one TSV row columns `estimate se df ci_low ci_high p_value r_version
edger_version sandwich_version` (tabs). No donor-level exports.

`replicell.workbench.api.create_app(*, workspace: Path, rscript: Path,
archive: Path, static: Path)`; `python -m replicell.workbench` serves on
127.0.0.1:8765 by default, `--port`, `--workspace`, `--rscript`, `--archive`,
`--static` optional. Defaults from checkout: ../replicell-data/workbench-v02,
../replicell-r/env/bin/Rscript, ../Replicell-four, workbench/dist.
Serve Vite build at `/`. Browser example files `/demo/{counts,donors,signature}.tsv`.

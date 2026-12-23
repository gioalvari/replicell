# Replicell v0.4 — portable research toolkit contract

Use one v0.3 score engine, audit, aggregate record and diagnostics. No new
statistical method and no change to frozen analyses. One population, one raw
pseudobulk per independent donor, two groups, optional numeric covariates.
Neither the SDK nor the UI proves donor independence or absence of leakage.

## Python surface (`src/replicell/sdk.py`, re-export from `replicell`)

`Signature.from_file(path)` reads gene,direction CSV/TSV into `.text`.
`Study.from_files(*, counts, donors, signature, title, cell_type, expected)`
accepts paths, `signature` may also be a Signature. `expected` positive or
negative. `Study.from_anndata(adata, *, signature, title, cell_type, expected,
donor, group, cell_type_key, case, control, layer, covariates=(), gene_key=None)`
accepts in-memory AnnData or an H5AD path. `Study.from_yaml(path)` delegates
to `replicell.project.load_study(path)`. No import-time heavy optional deps.

`study.audit()` returns a fresh plain audit dict, including protocol_sha256.
`study.run(*, protocol_sha256, confirmed, rscript=None, workspace=None)` always
revalidates, requires literal True and matching digest, returns `AnalysisResult`
with `.record` (same flat aggregate JSON as Workbench, id, created_utc,
robustness), `.to_dict()` and `.export(directory)` (new directory only,
result.json and summary.csv, no IDs, includes planning/LOO in JSON). Save via
existing History when workspace explicitly set, otherwise no persistence.
Use independent snapshots of inputs when constructing Study. Workbench lock
binds the actual analysis matrix and labels, not unused cells or file paths.
Do not claim raw-H5AD lineage from this hash. Reject invalid inputs with safe
ValueError or RuntimeError; never print data in errors. Demo and exported
results are for research only.

## Optional adapter `replicell.anndata_input`

`pseudobulk_texts(adata, *, cell_type, donor, group, cell_type_key, case,
control, layer, covariates=(), gene_key=None) -> tuple[str, str]` returns
counts and donors TSV text compatible with workbench.inputs.prepare. Filter by
exact cell type and require the two declared group levels among selected cells,
no silent dropping of extra groups. Validate keys, unique obs names, finite
whole nonnegative counts, donor consistency, numeric covariates and overflow.
`layer` must explicitly be `X`, `raw.X`, or a named layer; gene_key None =
var_names on that layer's correct axis, else specified var column. No silent
fallback to normalized X. Keep deterministic ordering. Use optional extra
`replicell[anndata]` for this path. Input is trusted local data only. Document
memory limits, do not densify whole sparse matrices.

## YAML and CLI

Config `replicell.yaml` schema 1, two alternative inputs, no unknown or
duplicate keys, paths relative to the config, not the process cwd. Example:

```yaml
version: 1
title: Synthetic demonstration
cell_type: Synthetic cell type
expected: positive
signature: signature.tsv
data:
  counts: counts.tsv
  donors: donors.tsv
```

Or replace `data` with:

```yaml
data:
  h5ad: cohort.h5ad
  layer: raw.X
  donor: donor_id
  group: disease
  cell_type_key: cell_type
  case: disease
  control: healthy
  covariates: [age]
  gene_key: feature_name
```

`covariates`, `gene_key` optional. No shell commands, plugins or executable
paths in YAML. `replicell init DIR` creates a new project with a usable copy of
the three synthetic inputs and YAML, no overwrites. `replicell validate
[CONFIG]` prints JSON audit. `replicell run [CONFIG] --lock HEX --confirm
[--rscript PATH]` prints aggregate JSON and saves in `<config-dir>/.replicell`
via SDK. Default CONFIG = `replicell.yaml`. `replicell report [CONFIG] --output
NEWDIR [--run-id UUIDHEX]` exports a saved study (latest if omitted) without
refitting; `replicell serve [CONFIG] [--port PORT] [--rscript PATH] [--archive
DIR]` serves the Workbench with this project's `.replicell` as default history.
No YAML is required for existing `python -m replicell.workbench` launcher.
All user data is local and private; create `.gitignore` inside new projects
to ignore inputs and `.replicell/`. Paths for outputs must not be reused.

## Packaging and runtime

`replicell.runtime.resolve_rscript(value=None) -> Path` uses explicit Rscript,
then REPLICELL_RSCRIPT, repo sibling runtime if in checkout, then PATH. No
silent fallback for an invalid explicit command. `runtime.static_dir()`,
`runtime.stats_dir()`, `runtime.demo_dir()` return Paths for local checkout or
installed resources. Wheel includes production UI, demo inputs, workbench.R,
R/score.R and R/workbench_robustness.R, never patient files or case results.
R, edgeR and sandwich installed separately. Source checkout required for
legacy paper reproduction commands. Do not publish during this milestone.

## Project switcher in the browser

Original default `/api/runs` and `/api/run` without a project header read and
write only the default history. Optional `X-Replicell-Project` is a slug
`[a-z][a-z0-9-]{0,39}` for children under workspace/projects, never a path.
`GET /api/projects` returns `{projects: string[]}` sorted, excluding default;
`POST /api/projects` accepts only `{name: slug}` and returns `{name:slug}`
(201, 409 on conflict), same POST protections. Reserve `default`. Named
projects must exist; reject symlinks and invalid or unknown selections. Store
no file paths in the browser. Switching project clears analysis form, audit,
selection and history; do not move results or allow stale requests across
projects. CLI projects are isolated by --workspace via serve; browser project
names are subprojects of that workspace, not arbitrary external directories.

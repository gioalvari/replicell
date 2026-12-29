# Command line and Python

The command line and the Python interface run the same analysis as the
[browser app](workbench.md). Scope: one cell type, one raw pseudobulk per independent donor, two groups (case,
control), optional numeric covariates. Replicell does not prove donor
independence or the absence of leakage. Results are for research only.
Exact rules: [portable-contract.md](portable-contract.md).

## Install

The [README](../README.md#install-without-docker) shows how to work from a copy of the
repository; there, put `uv run --project PATH_TO_REPOSITORY --frozen` before each
`replicell` command. To install Replicell as a normal program instead, download the wheel from the
[latest release](https://github.com/gioalvari/replicell/releases/latest). It includes
the browser app. Choose **one** of these (Replicell is not on PyPI):

```sh
uv tool install --python 3.12 "./replicell-0.9.0-py3-none-any.whl[anndata]"
# Or, in a Python 3.12 project environment, with the optional AnnData adapter:
uv pip install "./replicell-0.9.0-py3-none-any.whl[anndata]"
```

R is still required: install R with the `edgeR` and `sandwich` packages
separately. Rscript is found from `--rscript PATH`, then the
`REPLICELL_RSCRIPT` environment variable, then a runtime next to a source
checkout, then `PATH`. An invalid explicit `--rscript` is an error, not a
fallback. The commands for the old diabetes study (`prepare`, `primary`, ...) need a
copy of the repository.

## CLI: init → validate → run → report → serve

```sh
replicell init my-study            # new directory; never overwrites
cd my-study
replicell validate                 # prints the JSON audit
```

`init` copies the three synthetic demo inputs, a `replicell.yaml` and a
`.gitignore` that ignores the inputs and `.replicell/`. Read the audit
(group sizes, mapped and missing signature genes, design checks). If you
accept it, copy its `protocol_sha256` and run with that digest:

```sh
printf 'Paste the reviewed protocol_sha256: '
read -r digest
replicell run --lock "$digest" --confirm
```

`run` revalidates, refuses a digest that does not match the current inputs,
prints the aggregate JSON and saves it in `<config-dir>/.replicell`. Then:

```sh
replicell report --output results-1  # latest, or add --run-id ID
replicell serve                    # optional --port PORT --archive DIR
```

`report` exports a saved run without refitting into a new directory
(`result.json`, `summary.csv`); the local history ID stays out of both files.
Output paths are never reused. `CONFIG`
defaults to `replicell.yaml` for every command and can be given as the first
argument. The existing `python -m replicell.workbench` launcher needs no YAML.

## Histories: project root vs browser projects

- **Project-root history**: `<config-dir>/.replicell`, written by `run` and
  used by `serve` as the default history.
- **Named browser histories**: in the Workbench you can create named
  projects (lowercase slug, e.g. `pilot-2`; `default` is reserved). They are
  subprojects of the served workspace, not arbitrary directories, and the
  browser stores no file paths. Switching project clears the form, audit,
  selection and history view; results are never moved between projects.

Separate CLI projects are isolated by their own directory/workspace.

## YAML (`replicell.yaml`, schema 1)

Paths are relative to the YAML file. Unknown or duplicate keys are rejected;
no shell commands, plugins or executable paths are allowed.

```yaml
version: 1
title: Synthetic demonstration
cell_type: Synthetic cell type
expected: positive        # or negative
signature: signature.tsv
data:
  counts: counts.tsv
  donors: donors.tsv
```

Alternative AnnData input (requires `replicell[anndata]`):

```yaml
data:
  h5ad: cohort.h5ad
  layer: raw.X            # X, raw.X, or a named layer; never a silent fallback
  donor: donor_id
  group: disease
  cell_type_key: cell_type
  case: disease
  control: healthy
  covariates: [age]       # optional, numeric
  gene_key: feature_name  # optional; default var_names
```

Cells are filtered by exact cell type and summed per donor. Both declared
group levels must be present; other group levels are an error, not silently
dropped. Counts must be whole, finite and non-negative. Sparse matrices are
not fully densified, but plan for the entire H5AD to fit in memory. H5AD
input is also supported in the [local Workbench](h5ad-contract.md) from an
explicitly authorised directory; the browser does not upload the matrix.

## Data format and limits

Same as the Workbench ([workbench.md](workbench.md#input-format-three-csv-or-tsv-files)):

- **Counts**: `gene` column, then one raw integer count column per donor;
  all measured genes (at least 100 outside the signature; warning below 1,000).
- **Donors**: `donor,group[,covariates...]`, `group` is `case` or `control`,
  at least 4 donors per group, 0–5 numeric covariates, no blanks.
- **Signature**: `gene,direction` with `up`/`down`, unique genes, matched
  exactly and case-sensitively; both directions must be present.
- Limits: at most 200 donors, 60,000 genes and 4,000,000 count entries.

## SDK (notebook)

```python
from replicell import Signature, Study

sig = Signature.from_file("signature.tsv")
study = Study.from_files(
    counts="counts.tsv",
    donors="donors.tsv",
    signature=sig,
    title="Synthetic demonstration",
    cell_type="Synthetic cell type",
    expected="positive",
)
audit = study.audit()  # plain dict; review it first
result = study.run(protocol_sha256=audit["protocol_sha256"], confirmed=True)
result.record  # same aggregate JSON as the Workbench
result.export("results-sdk")  # new directory only
```

From AnnData (in memory or an H5AD path):

```python
study = Study.from_anndata(
    adata,
    signature=sig,
    title="Cohort A",
    cell_type="beta",
    expected="positive",
    donor="donor_id",
    group="disease",
    cell_type_key="cell_type",
    case="disease",
    control="healthy",
    layer="raw.X",
    covariates=("age",),
)
```

`Study.from_yaml("replicell.yaml")` loads a CLI project. `run` always
revalidates and needs `confirmed=True` plus the matching digest. Nothing is
saved in history unless you pass `workspace=`. Use a new directory under an
existing parent, or a private directory (mode `0700`). Pass the digest only after reviewing the
audit; reusing one blindly defeats the lock.

## Design constraints

- The lock binds the actual analysis matrix and labels, not file paths or
  unused cells; it is not proof of raw-H5AD lineage.
- Robustness checks are descriptive and never replace the main result.
- Errors never echo data values. Inputs are trusted local files; keep them
  and `.replicell/` private and out of version control.

# H5AD studies in the local workbench (v0.6)

Test one externally defined up/down signature in local `.h5ad` files, from the
browser, without writing code. Research use only. The exact rules are in
[h5ad-contract.md](h5ad-contract.md).

## Start

You need the `anndata` extra and an Rscript with edgeR and sandwich
([portable.md](portable.md)). Put the files in one folder, then either
double-click `Launch-Replicell-H5AD.command` (macOS, asks for the folder) or run:

```bash
.venv/bin/python -m replicell.workbench --h5ad-dir /path/to/folder
```

Open the printed address and choose **H5AD studies**. Files are read in place:
nothing is uploaded or copied. Subfolders and symbolic links are ignored. The
folder is visible to every browser project of that session, so use file names
that do not identify people.

## Choose a design

| Design | Files | Inference |
|---|---|---|
| One study | 1 | Case vs control donors, linear model with robust errors |
| Several cohorts | 2–30 | Each cohort as above. Two: side by side only. Three or more: random-effects synthesis ([multicohort.md](multicohort.md)) |
| Paired | 1 | Two conditions within the same 6–100 people, one-sample t test on the differences |

Paired and independent designs are never pooled together.

## Prepare the files

- **Counts:** choose a layer with raw whole counts. Normalised values are refused.
- **Two groups only:** within the chosen cell type, every cell must be case or
  control. A third group (for example prediabetes) stops the audit; save a copy
  without it. Replicell does not drop groups silently.
- **Covariates:** numeric, constant within a donor, at most five. Recode text
  such as sex as 0/1. Paired designs take none.
- **Genes:** the signature must use the same identifiers as the chosen gene
  column, for example Ensembl IDs in both.
- **Donors:** independent designs need at least four donors per group. Use one
  ID per person, not per sample.

## Try it with synthetic data

From a source checkout:

```bash
.venv/bin/python tests/h5_demo_fixture.py ../h5ad-demo
.venv/bin/python -m replicell.workbench --h5ad-dir ../h5ad-demo
```

1. Choose **Several cohorts**. Enter any title and contrast, and cell type `beta`.
2. Load `../h5ad-demo/signature.tsv`.
3. Add `cohort-a`, `cohort-b` and `cohort-c`. For each: layer `counts`, gene
   identifiers `var_names`, donor `donor`, cell type `cell_type`, group `group`,
   values `case` and `control`, covariate `age`.
4. Answer both review questions, run the audit, read it, confirm and run.

The three cohorts all point the same way, yet the combined result is
inconclusive: 0.896 (95% CI −0.658 to 2.450), because they differ widely.
`paired.h5ad` is for the **Paired** design, without covariates; it is not a
fourth cohort.

## Before you rely on a result

- Replicell cannot verify that people are independent, that cohorts are
  comparable, or that the signature was found in other data. You declare it.
- Changing any input clears the audit. Changing a file makes the lock stale.
- Results are **not** saved to run history. Download them before you leave.
- Memory grows with the matrix. A 63,350-cell, 26,936-gene file (510 MB
  compressed) was audited in about 8 seconds on an M4 Pro with 48 GB.

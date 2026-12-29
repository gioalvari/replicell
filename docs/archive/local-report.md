# Local report

`Replicell.html` is a single, self-contained file that summarises the case
study. Styles, script, data and the Figure 2A image are embedded, so the file
makes no network requests.

## Reading the report

- Open `Replicell.html` directly in a browser. Reading it requires no server,
  no R and no Python.
- **Print or save as PDF** uses the browser's print dialog.
- **Download CSV** buttons export the gene table and the bridge table that are
  already embedded in the page.

## What the report is, and is not

- It covers **one fixed T2D case study**: 17 T2D vs 17 ND donors, with
  prediabetic donors excluded. It does not accept uploaded data and is not a
  general model or tool.
- It is a personal, non-commercial project. Some inputs are restricted (see
  [Restricted reproducibility](../t2d-case-study.md#restricted-reproducibility)). The
  report contains aggregate results only, with no donor-level data.
  Leave-one-out fits appear only as a pooled range. Do not publish or
  redistribute the report.
- The score uses **78 of the 79** source genes. It is a partial proxy for the
  published signature, not the full signature.
- Secondary gene-level FDR is adjusted over the **78 mapped genes**. That is a
  different family from the transcriptome-wide FDR in the published edgeR
  tables, so the two sets of values are not comparable.
- The five highlighted genes (FTSJ3, RINT1, COASY, SLC35A2, SLC31A1) were
  chosen **after** the results were seen. They are exploratory and do not count
  as new confirmation.

## Rebuilding

Run the command from a source checkout. Write the output to a **new, private
directory outside the repository**. The command refuses to write into an
existing directory. It creates the directory with mode 0700 and the files with
mode 0600. The data are git-ignored and never committed.

```bash
.venv/bin/python -m replicell.report \
  --data /path/to/private/replicell-data \
  --mapping /path/to/private/FEATURE_MAPPING.tsv \
  --web web \
  --output /path/to/private/new-report
```

The command writes `Replicell.html` and `manifest.json`. The manifest holds
SHA-256 hashes of the inputs, of the web files, of the output and of the
module.

### Expected inputs

`--web` must contain `index.html`, `styles.css` and `app.js`. `index.html`
must contain each of `{{STYLES}}`, `{{APP}}` and `{{DATA}}` exactly once.

`--data` must contain the existing frozen outputs, at these paths:

```text
prepare-v1/manifest.json
prepare-v1/donors.tsv                 (hash-checked; used only for the leak check)
primary-v1/result.json
primary-v1/manifest.json
robustness-v1/manifest.json
robustness-v1/sensitivities.tsv
robustness-v1/secondary.tsv
bandesh-ev7-v1/ev7.tsv
bandesh-ev7-v1/manifest.json
bandesh-fig2a-v1/final/Figure-2A.png
bandesh-fig2a-v1/final/SHA256SUMS
bandesh-fig2a-v1/check-3.34.1/five_genes.tsv
bandesh-fig2a-v1/fit-3.34.1/refit.tsv
bandesh-fig2a-v1/fit-4.2.2/refit.tsv
bandesh-fig2a-v1/fit-4.10.7/refit.tsv
decomposition-v1/bridge.tsv
decomposition-v1/SHA256SUMS
```

These come from `replicell prepare`, `primary` and `robustness` (see the
[case study](../t2d-case-study.md)), and from the Figure 2A workflow in [figure-2a.md](figure-2a.md).
`decomposition-v1/` comes from `stats/decompose.R`. The script header
documents the stages and the sources. Run it from the repository root with an
R environment that has edgeR 4.10.7. Its destination must be a new directory:

```bash
../replicell-r/env/bin/Rscript --vanilla stats/decompose.R \
  ../replicell-data ../replicell-feasibility/FEATURE_MAPPING.tsv \
  ../replicell-data/decomposition-v1
```

It requires these existing inputs:

- the three refits (`bandesh-fig2a-v1/fit-3.34.1`, `fit-4.2.2` and `fit-4.10.7`);
- `bandesh-inputs-v1`;
- the original Zenodo `bandesh-zenodo/extracted/BetaPseudobulk.rds`;
- the `prepare-v1` and `robustness-v1` outputs.

### What is validated

- **Hash chain:**
  - The mapping hash must match the prepare, primary and robustness manifests.
  - `result.json` must match the primary and robustness manifests.
  - `secondary.tsv` and `sensitivities.tsv` must match the robustness manifest.
  - `ev7.tsv` must match its own manifest.
  - The figure, `five_genes.tsv` and the three `refit.tsv` files must match
    `final/SHA256SUMS`.
  - `bridge.tsv` must match `decomposition-v1/SHA256SUMS`.
  - `donors.tsv` must match the prepare manifest.
- **Sizes:**
  - 34 donors, and 63,350 of 99,029 cells included.
  - 79 source genes, of which 78 are mapped.
  - 7 sensitivity analyses plus 34 leave-one-out fits.
  - 22,492 genes in each refit.
  - Five genes per bridge stage.
- **Values:**
  - Every number must be finite or explicitly missing.
  - IDs must be unique.
  - Gene directions must agree between the mapping and `secondary.tsv`.
  - Each refit's `selected` flag must agree with its threshold.
  - The primary check must match the primary result.
- **Donor data:** only allowlisted aggregate fields are exported.
  `donors.tsv` is required, so this check is never skipped. No donor pseudonym
  may appear anywhere in the embedded data. The only exception is the
  base64-encoded figure, which is hash-verified and added after the check,
  because base64 text can contain pseudonym-like strings by chance.
- **Page safety:** the embedded JSON contains no literal `<`, `>` or `&`.
  Placeholders are filled in a single pass.

### What is not validated

- The scientific correctness of the upstream analyses. The command checks
  consistency and integrity only.
- Whether `decomposition-v1/bridge.tsv` agrees with its own `manifest.txt`. It
  is checked only against `SHA256SUMS`.
- The content of `web/`, beyond the placeholders and closing tags.
- The cohort counts of 17 T2D, 17 ND and 14 prediabetic donors. These are
  fixed constants, cross-checked only through the totals.

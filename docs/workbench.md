# Local workbench quickstart

The workbench is a local web app for research use only. It runs on your own
machine and serves only on the loopback address. It is not deployed or shared.
Each run tests one externally defined directional expression signature in two
independent groups of donor pseudobulks for **one cell type**. Every run is
exploratory. A run is not a preregistration.

The full interface contract is in [workbench-contract.md](workbench-contract.md).
The synthetic demo inputs are described in [workbench-demo.md](workbench-demo.md).

## Setup (macOS, from the checkout)

This guide assumes the R environment already exists at
`../replicell-r/env/bin/Rscript`, with edgeR and sandwich installed.

```bash
uv sync --frozen
cd workbench
npm ci            # public npm registry
npm run build     # writes workbench/dist
cd ..
.venv/bin/python -m replicell.workbench
```

Open <http://127.0.0.1:8765>.

Optional flags (defaults are relative to the checkout):

| Flag | Default | Purpose |
|---|---|---|
| `--rscript` | `../replicell-r/env/bin/Rscript` | R used for the fit |
| `--archive` | `../Replicell-four` | Prebuilt archived study site |
| `--workspace` | `../replicell-data/workbench-v02` | Private run history |
| `--static` | `workbench/dist` | Built front end |
| `--port` | `8765` | Port on 127.0.0.1 |

The four archived studies (T2D, IPF, AD, CRC) are read-only pages. They are not
user runs. Build them separately as described in [multicase.md](multicase.md).
Without them, the workbench reports that the archive is unavailable.

### Optional: double-click launcher

Once setup is done, double-click `Launch-Replicell.command` in the checkout, or
run `./Launch-Replicell.command`. It checks for `.venv` and `workbench/dist`,
then serves on 127.0.0.1 port 8765. If that port is busy, it uses the first
free port from 8766 to 8775. It never touches a service that was already
running. It waits up to 45 s for `/api/status`, then opens your default browser.
Set `REPLICELL_NO_BROWSER=1` to skip opening the browser. Keep the Terminal
window open while you use the workbench. Press Ctrl-C or close the window to
stop it; this stops only the server the launcher started.

## Input format: three CSV or TSV files

Each file must be UTF-8, and a BOM is optional. Each analysis uses raw
pseudobulk counts per donor for a single cell type. Working examples are in
`workbench/public/demo/`. These examples are fully synthetic. The schemas below
only show the shape of each file.

**Counts**: the first column is `gene`, followed by one column per donor. Each
row is a unique gene, and each value is a raw non-negative integer count. Every
donor library must be positive. Include all measured background genes, not
only the signature genes. The import requires at least 100 genes outside the
mapped signature and warns below 1,000. These are software safeguards, not
evidence that a targeted panel is suitable for TMM normalization.

```
gene	D_a	D_b	...
GENE1	12	0	...
```

**Donors**: one row per donor, with columns `donor,group` and then 0 to 5
optional numeric covariates. Each `group` is `case` or `control`, with at least
4 donors in each group. Blank cells are not allowed, and the workbench does no
categorical encoding or imputation.

```
donor	group	age
D_a	case	61
```

**Signature**: columns `gene,direction`, where `direction` is `up` or `down`.
Gene IDs must be unique.

```
gene	direction
GENE1	up
```

Limits: at most 200 donors, 60,000 genes and 4,000,000 count entries.

### Matching and covariates

- Donor IDs must match exactly between the counts columns and the donors rows.
  Every donor must appear in both files.
- Signature genes are matched to count genes exactly, and matching is
  case-sensitive. Both `up` and `down` genes must be present. The audit shows
  missing genes before you lock the run. Genes are not imputed or chosen by
  disease signal.
- Every covariate column is entered as a main effect. Designs are rejected if
  they are rank-deficient, have a donor leverage of 0.99 or more, or have fewer than 3
  residual degrees of freedom.

## Audit, lock and run

1. **Audit** validates the inputs and shows group sizes, mapped and missing
   genes, covariates, degrees of freedom and warnings. It also creates a
   digest that binds the inputs, the settings and the method version. The
   audit computes no outcome.
2. **Lock and run**: confirm that the donors are independent, that the
   signature is external, and that coverage is adequate. The server checks the
   inputs again against the lock before it fits. Any edit to the inputs
   invalidates the audit.

## Reading results

- Score per donor: TMM-normalised log2 CPM (prior count 2), computed as the
  mean of the `up` genes minus the mean of the `down` genes. The same difference in
  background genes of similar expression is then subtracted, so that uneven cells or
  reads do not count as a change in the signature.
- OLS of the score on an intercept, case vs control and the covariates. The
  estimate is case minus control, with HC2 standard errors, a t test with
  Satterthwaite degrees of freedom (usually fewer than the residual ones, and not a
  whole number) and a two-sided nominal 95% CI.
- Verdict: `supported` if the CI excludes zero on the expected side,
  `opposite` if it excludes zero on the other side, and `inconclusive`
  otherwise. The verdict is a single exploratory result. It is not evidence of
  replication.

## Robustness checks (new runs, v0.3)

Planning works from the design alone. On the 24-donor synthetic design, a planned 80%
gave 80% detection with equal variances and 76% with one unequal-variance pattern
(200,000 simulated studies). The [older check](workbench-power-validation.md) describes
the method used up to version 0.8.

New runs add a robustness section next to the main result. It uses the same
three input files; there are no new input formats. The rules are in
[robustness-contract.md](robustness-contract.md). The main estimate, CI and
verdict are computed exactly as above. **No check below can override or
replace the main result**, and there is no pooled or combined verdict.

- **Alternative adjustments**: with covariates, the effect is refitted without
  any covariates and, with two or more, leaving out each covariate in turn.
  These are descriptive alternatives only, with no p-values or model choice.
  `unavailable` means that alternative could not be estimated on these data.
- **Leave-one-donor-out**: each donor is removed once and the fit is redone.
  The panel shows how many deletions were estimable, how many **flip** the
  sign relative to the main estimate, and the lowest and highest leave-out
  estimates. That min–max **range is not a confidence interval**. A flip
  means the result depends on donor-level influence; it does not say why.
  No per-donor estimates or donor labels are shown or exported.
  Status `complete` = all deletions estimable, `partial` = some,
  `unavailable` = none. `budget` means the check was skipped because the
  data were too large for the cost cap (genes × donors² above 60 million);
  the workbench never subsamples instead.
- **Planning (power and MDE)**: computed from the design only, not from the
  observed effect. Power is given at effects of 0.2, 0.5 and 0.8 **residual
  standard deviations of the score**, and the MDE is the effect (same units)
  with 80% power at two-sided alpha 0.05. It assumes homoskedastic Gaussian
  errors, so it is only approximate for the robust analysis. Use it prospectively,
  to plan a next study; it is not post hoc observed power and does not
  explain a null result.

Treat these checks as pointers to possible next steps, not diagnoses.

**Older (v0.2) runs** in history stay readable and exportable as before. They
have no robustness section, and none is invented for them. A lock from a v0.2
audit does not authorise a new run; audit again.

## Privacy and history

- Use de-identified inputs only. Donor IDs do not appear in results, history,
  downloads or logs.
- The title and cell type are **public report labels**. Covariate names and
  missing gene IDs are kept in each run record. Do not put identifying
  information in them.
- History displays the 50 most recent runs. Older aggregate records remain
  in the workspace's `runs/` directory until you remove them. Downloads
  (JSON, CSV, print to PDF) are created in the browser.
- Input files are sent to the server on this Mac, not to a cloud service.
  Only external publication links require internet access.

## Not supported

The **New analysis** form does not accept paired designs or H5AD files; use
[H5AD studies](h5ad.md) for those. Compositional and gene-wise tests are not
supported. In New analysis, pseudobulk the data per donor before you import it.

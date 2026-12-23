# Replicell

[![CI](https://github.com/gioalvari/replicell/actions/workflows/ci.yml/badge.svg)](https://github.com/gioalvari/replicell/actions/workflows/ci.yml)

**Does a gene signature found in one group of people hold up in another?**

Single-cell studies often report a "signature": genes that go up or down in a
disease, in one cell type. Replicell tests a published signature in an
independent cohort, counting people rather than cells, and reports whether the
data support it, contradict it or cannot tell.

It runs on your own computer, through a browser, a command line or Python.
Research use only: it is not a diagnostic tool.

![Result page with synthetic data](docs/workbench.png)

## Why it is needed

- **Cells are not independent patients.** Thousands of cells from ten people are
  still ten people. Treating cells as replicates makes weak results look certain.
- **A small p-value is not enough.** In our diabetes data, about 17% of random
  gene sets would also have passed the main test.
- **Groups can differ for technical reasons,** such as fewer cells or less
  sequencing in patients than in controls.

## How it works

1. **Input.** Raw counts for one cell type, a table of donors (case or control,
   plus covariates such as age) and the signature (genes marked up or down).
   Counts can come from `.h5ad` files or CSV/TSV tables.
2. **One profile per donor.** Cells are summed, so each person counts once.
3. **One score per donor.** After normalisation (edgeR TMM, log2 CPM), the score
   is the mean of the up genes minus the mean of the down genes.
4. **Comparison.** A linear model compares cases with controls, adjusted for the
   covariates, with robust (HC3) 95% confidence intervals.
5. **Audit first.** The inputs are checked and locked before the result is
   shown. If they change, the audit must be repeated.

| Verdict | Meaning |
|---|---|
| Supported | The whole interval lies on the expected side of zero |
| Opposite | The whole interval lies on the other side |
| Inconclusive | The interval includes zero. This is not proof of no effect |

Further checks sit beside the verdict and never change it:

- 2,000 random gene sets of similar expression;
- differences in cells and sequencing depth between groups;
- leaving out one donor at a time, and alternative adjustments.

It also handles several cohorts together (random-effects synthesis from three
cohorts up) and paired samples from the same person.

## Example: type 2 diabetes

A 79-gene β-cell signature from [Elgamal et al. 2023](https://doi.org/10.2337/db23-0130),
tested in donors from [Bandesh et al. 2026](https://doi.org/10.1038/s44318-026-00744-w)
(17 with T2D, 17 without; 78 of the 79 genes available):

| | Result |
|---|---|
| Score difference, T2D minus controls | **1.35** (95% CI 0.91 to 1.80): supported |
| Random gene sets reaching the signature | 0 of 2,000 |
| Median β cells per donor | 1,311 in T2D, 2,566 in controls: flagged |
| Difference after adjusting for cell number | 1.18 (95% CI 0.63 to 1.73) |

The signature carries over in this cohort. It does not show that the genes cause
the disease, and part of the difference may relate to patients having fewer β
cells. Details: [docs/t2d-case-study.md](docs/t2d-case-study.md).

## Try it with Docker

Docker includes R and everything else. The first build takes a few minutes.

```bash
docker build -t replicell .
docker run --rm -p 127.0.0.1:8765:8765 -v replicell-data:/workspace replicell
```

Open <http://127.0.0.1:8765> and load the synthetic demo. Keep `127.0.0.1` in the
command: the app has no login. To use your own `.h5ad` files, add
`-v /path/to/folder:/h5ad:ro` before `replicell` and `--h5ad-dir /h5ad` after it.

## Install without Docker

You need Python 3.12, [uv](https://docs.astral.sh/uv/), and R with the `edgeR`
and `sandwich` packages. `micromamba create -f stats/environment.yml`
installs the tested R versions.

```bash
uv sync --locked --extra anndata
uv run --frozen replicell init demo
cd demo
uv run --project .. --frozen replicell validate
```

`validate` prints the audit, including `protocol_sha256`. Use that value to run:

```bash
uv run --project .. --frozen replicell run --lock HASH --confirm --rscript /path/to/Rscript
```

For the browser app, build the interface once with Node.js, then start it:

```bash
cd workbench && npm ci && npm run build && cd ..
uv run --frozen python -m replicell.workbench --rscript /path/to/Rscript
```

Open <http://127.0.0.1:8765> and load the synthetic demo.

## Limits

- Replicell cannot verify that donors are distinct people or that two cohorts do
  not overlap. You must confirm it.
- The random-set check resamples genes, not people, so it is descriptive.
- How often the full analysis errs with very few donors has not yet been
  measured completely.
- The diabetes result cannot be rebuilt from this repository alone: the gene
  mapping and the study protocol are private while data rights are reviewed.
- Tested on Apple Silicon Macs and Linux (x86-64), not on Windows.

## Where to find things

| Path | Content |
|---|---|
| [docs/workbench.md](docs/workbench.md) | Browser app |
| [docs/h5ad.md](docs/h5ad.md) | Working from `.h5ad` files |
| [docs/portable.md](docs/portable.md) | Command line and Python |
| [docs/multicohort.md](docs/multicohort.md) | Several cohorts |
| [docs/diagnostics-contract.md](docs/diagnostics-contract.md) | Random-set and balance checks |
| [docs/multicase.md](docs/multicase.md) | Other cases: IPF, Alzheimer's, colorectal cancer |
| `src/replicell/` | Python code |
| `stats/` | Statistical models in R |
| `workbench/` | Browser interface (React, TypeScript) |
| `tests/` | Tests, on synthetic data only |

## License

The **code** is licensed under Apache 2.0. The license does **not** cover the
data. The source supplement (CC BY-NC-SA 4.0), the CELLxGENE data, Table EV1
and every derived file (mapping, counts, donor metadata) remain under their own
terms and are not redistributed here.

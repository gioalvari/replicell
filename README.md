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
- **A small p-value is not enough.** In our [diabetes data](docs/t2d-case-study.md), about 11% of random
  gene sets would also have passed the main test.
- **Groups can differ for technical reasons,** such as fewer cells or less
  sequencing in patients than in controls.

## How it works

![How Replicell works: a published signature and cells from new people become one score per person; patients and controls are compared; the 95% interval gives the verdict, with three checks beside it](docs/how-it-works.svg)

1. **Input.** Raw counts for one cell type, a table of donors (case or control,
   plus covariates such as age) and the signature (genes marked up or down).
   Counts can come from `.h5ad` files or CSV/TSV tables.
2. **One profile per donor.** Cells are summed, so each person counts once.
3. **One score per donor.** After normalisation (edgeR TMM, log2 CPM), the score
   is the mean of the up genes minus the mean of the down genes, relative to other
   genes of similar expression. This cancels shifts caused by uneven cells or reads.
4. **Comparison.** A linear model compares cases with controls, adjusted for the
   covariates, with robust 95% confidence intervals.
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

## Example you can rerun: heart failure

Genes that change in heart fibroblasts in dilated cardiomyopathy
([Koenig et al. 2022](https://doi.org/10.1038/s44161-022-00028-6)), tested in
other people ([Reichart et al. 2022](https://doi.org/10.1126/science.abo1984):
44 patients, 12 controls; 687 of 714 genes available).

| | Result |
|---|---|
| Score difference, patients minus controls | **1.27** (95% CI 0.98 to 1.55): supported |
| Random gene sets reaching the signature | 0 of 2,000 |
| Only genes not shared with other cell types | 1.16 (95% CI 0.87 to 1.45) |
| Median cells per donor | 653 in patients, 623 in controls |

The rules were [published](examples/heart-dcm/PROTOCOL.md) before the result was
computed. A positive result was expected: this shows that the method can be
rerun, not a discovery. One command downloads the public data (978 MB) and
repeats everything: see [examples/heart-dcm](examples/heart-dcm/README.md).

A second example, in type 2 diabetes, shows a case with a warning: patients had
about half as many cells as controls. See
[docs/t2d-case-study.md](docs/t2d-case-study.md).

A third example tests a contested Alzheimer signature in 200 other people. The main list
went in the published direction, but the difference was about one eighth of the
expected one, and two of six lists did not replicate. See
[examples/alzheimer](examples/alzheimer/README.md).

For a worked example, the error rates and the defects we found and corrected, read the
[technical report](report/replicell-report.pdf) (PDF).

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

You need [uv](https://docs.astral.sh/uv/) (it installs Python for you) and R with the
`edgeR` and `sandwich` packages. If you do not have them,
[micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html)
installs the tested versions in a folder of their own:

```bash
git clone https://github.com/gioalvari/replicell && cd replicell
uv sync --locked --extra anndata
micromamba create -y -p ./r-env -f stats/environment.yml
export REPLICELL_RSCRIPT="$PWD/r-env/bin/Rscript"
```

If you already have R, set `REPLICELL_RSCRIPT` to your own `Rscript`. Then create a demo
project with synthetic data and check its inputs:

```bash
uv run --frozen replicell init demo
cd demo
uv run --project .. --frozen replicell validate
```

`validate` prints the audit. Read it, then copy its `protocol_sha256` in place of `HASH`:

```bash
uv run --project .. --frozen replicell run --lock HASH --confirm
cd ..
```

The demo ends with the verdict `inconclusive`. For the browser app, build the interface once
with Node.js 22 or later, then start it:

```bash
(cd workbench && npm ci && npm run build)
uv run --frozen python -m replicell.workbench
```

Open <http://127.0.0.1:8765> and load the synthetic demo.

## Limits

- Replicell cannot verify that donors are distinct people or that two cohorts do
  not overlap. You must confirm it.
- The random-set check resamples genes, not people, so it is descriptive.
- With few donors it misses many real differences. In
  our simulations on real [heart](validation/verdict/README.md) and
  [blood](validation/blood/README.md) donors, false alarms were 3% to 6% (expected: 5%).
  But with 6 donors per group a clear difference was found 82% of the time in healthy
  blood, 63% in the heart and only 34% in lupus, where patients differ more. "Inconclusive" does not mean "not
  replicated".
- Those figures assume that every gene changes by 0.5 log2 units. If only half of the genes
  replicate, 6 donors per group find it 11% to 35% of the time, 20 donors 33% to 81%. If a few
  genes carry most of the change, our figures are optimistic
  ([details](validation/partial/README.md)).
- With extremely uneven cell numbers (50 against 400 per donor) the verdict still leaned
  slightly in the heart, though not in blood: it wrongly put the group with fewer cells lower 3.3% of the time instead of
  2.5%. Version 0.9 reduced this error and made the verdict less cautious, so estimates
  differ slightly from older versions.
- These error rates come from two tissues, one cell type in each. They may differ elsewhere.
- For comparison, testing single cells instead of donors gave false alarms
  [more than 90% of the time](validation/methods/README.md).
- Uneven numbers of cells used to cause false alarms in the random-set check and in
  paired verdicts. Version 0.8 corrects this; on
  [89 real longitudinal blood pairs](validation/paired/README.md) equalised paired false
  alarms were 4.3% to 5.4%. However, with strongly uneven cell counts (50 vs 200),
  single-draw read thinning flipped 9% of null verdicts across random seeds, so paired
  mode remains experimental. Repeat paired or uneven analyses made with older versions.
- Signatures must include both "up" and "down" genes; one-sided gene lists are not supported.
- The heart example can be rebuilt from public data. The diabetes one cannot:
  its gene mapping and protocol are private while data rights are reviewed.
- "Supported" means that a difference exists in the expected direction, not that it is as
  large as published. With many donors even a tiny one is supported: read the size too.
- We have no example yet where a main signature clearly fails. In the Alzheimer example only
  two secondary lists do.
- Tested on Apple Silicon Macs and Linux (x86-64), not on Windows.

## Where to find things

| Path | Content |
|---|---|
| [docs/workbench.md](docs/workbench.md) | Browser app |
| [docs/h5ad.md](docs/h5ad.md) | Working from `.h5ad` files |
| [docs/portable.md](docs/portable.md) | Command line and Python |
| [docs/multicohort.md](docs/multicohort.md) | Several cohorts |
| [docs/diagnostics-contract.md](docs/diagnostics-contract.md) | Random-set and balance checks |
| [examples/heart-dcm](examples/heart-dcm/README.md) | Real example with public data |
| [examples/alzheimer](examples/alzheimer/README.md) | A contested signature, tested in 200 people |
| [report/](report/replicell-report.pdf) | Technical report and the script that builds it |
| [docs/archive](docs/archive/README.md) | Early case studies, no longer updated |
| `src/replicell/` | Python code |
| `stats/` | Statistical models in R |
| `workbench/` | Browser interface (React, TypeScript) |
| `tests/` | Tests, on synthetic data only |

## Cite

Alvari, G. (2026). *Replicell* (version 0.9.2). Zenodo.
<https://doi.org/10.5281/zenodo.25751932>

This DOI always leads to the latest version. That page lists the DOI of each version.

## License

The **code** is licensed under Apache 2.0. The license does **not** cover the
data. The gene lists in `examples/heart-dcm` come from Koenig et al. 2022 and are
under CC BY 4.0. Those in `examples/alzheimer` come from Mathys et al. 2019 and from
Lee et al. 2026 (CELLxGENE). For the diabetes study, the source supplement (CC BY-NC-SA 4.0),
the CELLxGENE data, Table EV1 and every derived file remain under their own terms
and are not redistributed here.

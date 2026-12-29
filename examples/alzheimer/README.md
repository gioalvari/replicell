# A contested Alzheimer signature

Can Replicell say that a published signature does **not** hold in other people? The rules
are in [PROTOCOL.md](PROTOCOL.md), committed before any comparison in the test cohort.
The output is [results.json](results.json).

**Short answer: partly.** The main list goes in the published direction, but the
difference is about one eighth of what the paper would suggest. Two of the six lists, in
microglia and oligodendrocyte precursors, did not replicate. This is not a clear-cut
failure of the whole study.

## The question

[Mathys et al. 2019](https://doi.org/10.1038/s41586-019-1195-2) listed genes changed in
Alzheimer's disease in six brain cell types. [Murphy et al. 2023](https://doi.org/10.7554/eLife.90214)
argued that most are false, because the main test counted cells instead of people. We
tested the lists in 100 patients and 100 controls from another brain bank
([Lee et al. 2026](https://doi.org/10.1038/s41586-025-09573-z), Mount Sinai).

## Results

Differences are in log2 units, patients minus controls. "Expected" is the average change
reported in the original study. "Much smaller" and "not replicated" both mean that the whole
interval is below half of it.

| Cell type | Genes up / down | Expected | Measured (95% CI) | Reading |
|---|---|---|---|---|
| **Excitatory neurons** (main) | 182 / 549 | 0.85 | 0.10 (0.02 to 0.18) | Supported, much smaller |
| Inhibitory neurons | 2 / 50 | 1.60 | 0.16 (0.04 to 0.27) | Supported, much smaller |
| Astrocytes | 37 / 31 | 1.41 | 0.23 (0.13 to 0.33) | Supported, much smaller |
| Oligodendrocytes | 100 / 67 | 0.92 | 0.14 (0.03 to 0.24) | Supported, much smaller |
| Oligodendrocyte precursors | 10 / 18 | 1.32 | 0.03 (−0.07 to 0.12) | Not replicated |
| Microglia | 22 / 13 | 2.32 | 0.05 (−0.09 to 0.20) | Not replicated |

## The comparison lists

To check that the test cohort can show a difference, we made lists of the same size by
counting people, in a third group of brains (79 patients, 24 controls). Most of their
genes were not significant there either.

| Cell type | Genes up / down | Expected | Measured (95% CI) | Reading |
|---|---|---|---|---|
| **Excitatory neurons** (main) | 182 / 549 | 1.05 | 0.18 (0.09 to 0.26) | Supported, much smaller |
| Inhibitory neurons | 2 / 50 | 3.65 | 0.05 (−0.31 to 0.41) | Not replicated |
| Astrocytes | 37 / 31 | 2.33 | 0.23 (0.12 to 0.35) | Supported, much smaller |
| Oligodendrocytes | 100 / 67 | 1.53 | 0.11 (0.01 to 0.20) | Supported, much smaller |
| Oligodendrocyte precursors | 10 / 18 | 1.94 | 0.09 (−0.03 to 0.20) | Not replicated |
| Microglia | 22 / 13 | 2.17 | 0.26 (0.13 to 0.39) | Supported, much smaller |

Again four of six were supported, all much smaller than expected. So:

- The test cohort **can** show differences, also in microglia, where the Mathys list
  did not replicate.
- We **cannot** say that the Mathys lists did worse because they counted cells. Lists made
  by counting people shrank almost as much.
- Changes found in one Alzheimer study were much smaller in another. Discovery
  studies overstate changes, and brains and diagnoses differ between studies.

## What it teaches about the software

With 200 people, even a very small difference is "supported". The verdict says that a
difference exists in the expected direction, not that it is as large as published.
**Always read the size too.**

## Limits

- The main result is fragile. Patients had 16% fewer reads per person. After adjusting
  for this, the estimate is 0.07 and the interval just reaches zero (-0.0003 to 0.14).
- "Expected" is a generous reference: our score shrinks changes of weakly
  expressed genes. This makes "much smaller" easier to reach.
- Mathys et al. compared more with less Alzheimer pathology; we compare patients with
  controls. The contrasts are similar, not identical.
- With 12 analyses, one false "supported" would not be surprising. Inhibitory
  neurons have only two "up" genes.
- The brains for the comparison lists came from the same source as those of Mathys et al., so
  some people may be the same.
- "Not replicated" concerns the list as a whole in that cell type, not each gene.

## Run it

You need the [normal installation](../../README.md#install-without-docker). The first
command transfers about 13 GB but keeps only 170 MB. From the repository root:

```bash
uv run --frozen --extra anndata python examples/alzheimer/prepare.py DATA
uv run --frozen python examples/alzheimer/run.py DATA --rscript /path/to/Rscript
```

`DATA` is a folder of your choice. The run writes `results.json`; `git diff` shows any
change. The gene lists are already here; `make_signatures.py` and `make_comparison.R`
rebuild them. This example is not part of the automatic checks, because of the download.

## Sources

Mathys lists: from the [public code](https://github.com/neurogenomics/reanalysis_Mathys_2019) of
Murphy et al. (MIT). Cells: Lee et al. 2026, through CELLxGENE.

# Replicell

Replicell prepares donor-level counts for a study of whether a published type 2
diabetes (T2D) β-cell signature carries over to a second single-cell cohort.
The `replicell` CLI covers this T2D case study; an offline extension adds IPF,
AD and colorectal cancer (CRC) cases ([docs/multicase.md](docs/multicase.md)). `replicell prepare`
verifies the SHA-256 hashes of all four inputs against the versions selected
for this study before processing.

**Portable toolkit (v0.4):** CLI, Python SDK and AnnData input for your own
studies — see [docs/portable.md](docs/portable.md).

**Multi-cohort synthesis (v0.5):** audit and pool several v0.4 studies of one
contrast (CLI and SDK, offline report) — see [docs/multicohort.md](docs/multicohort.md).

**H5AD studies in the browser (v0.6):** one study, several cohorts or a paired
design from local `.h5ad` files — see [docs/h5ad.md](docs/h5ad.md).

**Local web workbench:** see the quickstart in [docs/workbench.md](docs/workbench.md).
New workbench runs (v0.3) add descriptive robustness checks (alternative
adjustments, leave-one-donor-out, design-based power) that never override the
main result; older v0.2 runs stay readable. See
[docs/robustness-contract.md](docs/robustness-contract.md).

**Status:** `replicell prepare` produces donor-level inputs. `replicell primary`
uses those inputs for a single prespecified, adjusted score contrast.
`replicell robustness` checks its sensitivity and runs secondary gene-level
tests. These score analyses do not reproduce the published differential
expression pipeline. That pipeline is refitted separately, as described in
[docs/figure-2a.md](docs/figure-2a.md). The results are summarised in a
standalone offline report, described in
[docs/local-report.md](docs/local-report.md).

## Case study

| Role | Reference |
|---|---|
| Source signature | Elgamal et al., *Diabetes* 2023, [doi:10.2337/db23-0130](https://doi.org/10.2337/db23-0130). Supplementary Table 9 ([Figshare](https://doi.org/10.2337/figshare.23925765)) lists 79 β-cell genes (59 up, 20 down). |
| Target article | Bandesh et al., *EMBO J* 2026, [doi:10.1038/s44318-026-00744-w](https://doi.org/10.1038/s44318-026-00744-w). Donor metadata come from Table EV1. |
| Target data | CELLxGENE β-cell H5AD, [dataset version `faacd98e-af54-459d-8a7a-74427766bc81`](https://datasets.cellxgene.cziscience.com/faacd98e-af54-459d-8a7a-74427766bc81.h5ad) |

Key design facts:

- **Groups: 17 T2D vs 17 non-diabetic (ND).** Prediabetic (PD) donors are
  excluded. Technical libraries are collapsed so that each donor counts once.
- **78 vs 79 genes.** The source lists 79 genes. 78 of them (58 up, 20 down)
  map to stable Ensembl IDs in the target. One gene (AC027031.2) is absent from
  the target and is not imputed. Any later score is therefore a partial proxy
  for the published signature.
- Donor independence between the cohorts is reported by the target authors
  but has not been certified independently.

## Restricted reproducibility

Running the pipeline requires four local inputs, stored outside this repository:

| Input | Availability |
|---|---|
| β-cell H5AD | Public download (CELLxGENE, link above). |
| Table EV1 (`.xlsx`) | [Public supplement of the target article](https://pmc-oa-opendata.s3.amazonaws.com/PMC13226668.1/44318_2026_744_MOESM1_ESM.xlsx). |
| `FEATURE_MAPPING.tsv` | **Private.** It is derived from a CC BY-NC-SA 4.0 supplement and is kept local pending rights review. |
| `STUDY_PROTOCOL.md` | **Private.** It is the frozen analysis protocol that the run is bound to. |

Without the private mapping and protocol, `replicell prepare` cannot be
reproduced end to end. The test suite still runs, because it uses only
synthetic data.

## Setup

Requires Python 3.12 and [uv](https://docs.astral.sh/uv/).

```bash
uv sync --locked
uv run --frozen pytest
```

The tests are synthetic and do not need any of the restricted inputs.

## Prepare the inputs

```bash
uv run --frozen replicell prepare \
  --h5ad /path/to/beta.h5ad \
  --ev1 /path/to/EV1.xlsx \
  --mapping /path/to/FEATURE_MAPPING.tsv \
  --protocol /path/to/STUDY_PROTOCOL.md \
  --output /path/to/new-run
```

Choose a **nonexistent** output directory outside the repository, under an
existing private directory. The command refuses to overwrite a previous run.
Keep all three outputs private:

| File | Content |
|---|---|
| `counts.tsv` | Pseudobulk counts as integers, covering **every** gene × the 34 included donors. |
| `donors.tsv` | Pseudonyms in matrix order, diagnosis, age, sex, chemistry, both sources of BMI and cell totals. |
| `manifest.json` | Input hashes, software versions and run provenance. |

The output contains no group contrasts, scores or differential-expression
results. Donor or sample identifiers must not be reported publicly, and the
CELLxGENE terms prohibit re-identification.

## R environment and synthetic checks

The tested Apple Silicon environment uses R 4.5.3, Bioconda
[edgeR](https://bioconductor.org/packages/edgeR/) 4.10.7, limma 3.68.5 and
[sandwich](https://cran.r-project.org/package=sandwich) 3.1.3. To restore it
from the repository root, use micromamba (tested with 2.10.0) and a new prefix.
Allow network access for the public packages. The explicit lock is for
`osx-arm64` only, not a generic Bioconductor release.

```sh
micromamba create --no-rc -y -p "$PWD/../replicell-r-restored" -f stats/replicell-r-osx-arm64.lock.txt
export PATH="$PWD/../replicell-r-restored/bin:$PATH"
```

Run the checks from the repository root:

```sh
Rscript --vanilla stats/tests/test_score.R
Rscript --vanilla stats/tests/test_model.R
Rscript --vanilla stats/tests/test_simulation.R
Rscript --vanilla stats/validate_synthetic.R 2000 20261221
```

The last command prints aggregate TSV. Four regression scenarios use simulated
scores for 34 synthetic donors, with 2,000 replicates each. The null scenarios
estimate false-positive rates under equal and unequal variance. The alternatives
use effects of ±1.07 residual standard deviations. Wilson intervals describe
Monte Carlo uncertainty, not uncertainty about human donors.

Three separate examples start with artificial counts and exercise TMM,
log-CPM scoring and the HC3 regression together. These are integration checks,
not a calibration study of the full count-to-inference pipeline. A successful
exit checks execution and consistency, not biological replication.

For the seed above, two separately provisioned prefixes on the same Mac
produced byte-identical TSV under `LC_ALL=C`. There were no failed fits.
The simulated two-sided rejection rates were 3.55% and 2.75% under the equal-
and unequal-variance nulls respectively, below the nominal 5% in both cases.
This balanced synthetic design does not establish power in the study cohort.

## Primary score contrast

Use the editable checkout and the R environment above. To run the synthetic
Python-to-R integration test explicitly, set `REPLICELL_TEST_RSCRIPT` to the
absolute path to `Rscript` when running `pytest`. The test skips if neither
that setting nor a local `Rscript` on `PATH` is available.

```bash
uv run --frozen replicell primary \
  --prepared /path/to/new-run \
  --mapping /path/to/FEATURE_MAPPING.tsv \
  --protocol /path/to/STUDY_PROTOCOL.md \
  --rscript /path/to/env/bin/Rscript \
  --output /path/to/new-primary-run
```

Use a new directory outside the checkout. The command verifies the prepared
TSVs against the preparation manifest and checks the frozen mapping and
protocol. It writes an aggregate `result.json` and a `manifest.json` recording
hashes and runtime versions. Preserve both with the original preparation files.

The **partial proxy** uses 78 of 79 published genes. Each donor's score is
the mean log2 CPM of 58 up genes minus the mean of 20 down genes, using TMM
and a prior count of 2. The estimate is the adjusted T2D minus ND difference
in score units, not a fold change of any single gene. The model adjusts for
age, sex and 10x chemistry. A two-sided 95% interval (HC3, t reference, 29 df)
entirely above zero supports the hypothesised direction; one entirely below
zero indicates the opposite direction. An interval containing zero is
inconclusive, not evidence of equivalence. This retrospective contrast does
not establish causality or replicate each gene individually.

## Sensitivity and secondary analyses

```bash
uv run --frozen replicell robustness \
  --prepared /path/to/new-run \
  --primary /path/to/new-primary-run \
  --ev1 /path/to/EV1.xlsx \
  --mapping /path/to/FEATURE_MAPPING.tsv \
  --protocol /path/to/STUDY_PROTOCOL.md \
  --rscript /path/to/env/bin/Rscript \
  --output /path/to/new-robustness-run
```

Keep the new results directory private. `sensitivities.tsv` includes a check
against the archived primary result, the 66 exact symbol matches, separate
adjustments for BMI from each source, the subset of centres contributing both
groups, separate arm means and 34 leave-one-donor-out fits. Each subset has
its own TMM normalisation. The down-arm estimate is on its natural scale, so
**negative** is its expected direction. The leave-one-out rows have no donor
labels. These are dependent diagnostics, not independent replication attempts.

`secondary.tsv` reports gene-level T2D vs ND effects. The eligibility rule was
specified *after* the aggregate result, before examining gene-level results:
edgeR `filterByExpr` defaults with the primary design and TMM-adjusted library
sizes. Quasi-likelihood fitting uses all eligible genes. Benjamini–Hochberg
adjustment covers exactly the 78 mapped genes; untestable genes remain in the
family with p = 1 and no fold-change estimate. Directional agreement is not
the same as meeting FDR < 0.05. No secondary result replaces the primary test.

## Figure 2A reproduction

To repeat the target article's beta-cell edgeR analysis and Figure 2A, see
[docs/figure-2a.md](docs/figure-2a.md).

## Local report

To read or rebuild the standalone `Replicell.html` report, see
[docs/local-report.md](docs/local-report.md).

## Offline multi-study extension

An offline extension keeps the T2D study frozen and adds an IPF cell-type
proportion case and an AD expression transport case, combined in one local
site. A fourth case tests the direction of a CRC B-cell composition finding in
a separate four-case site using 16 matched patients. Commands, sources and data handling are in
[docs/multicase.md](docs/multicase.md). It is unpublished personal work; no
datasets or derived files are redistributed.

## License

The **code** is licensed under Apache 2.0. The license does **not** cover the
data. The source supplement (CC BY-NC-SA 4.0), the CELLxGENE data, Table EV1
and every derived file (mapping, counts, donor metadata) remain under their own
terms and are not redistributed here.

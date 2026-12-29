# Offline multi-study extension

The multi-study extension adds two transport cases to the frozen T2D study and
joins all three in one offline site. It runs locally, needs no network once the
inputs are in place, and is personal work, not peer reviewed; its data and outputs stay local.

| Case | Question | Status |
|---|---|---|
| T2D | β-cell signature score transported to a second cohort | **Frozen.** Re-exported from existing results, not refitted. |
| IPF | Cell-type proportion shift in idiopathic pulmonary fibrosis | New, bound to `protocols/ipf.md`. |
| AD | Does a microglial signature transfer to Microglia-PVM nuclei grouped by Alzheimer's neuropathology, not dementia? | New, bound to `protocols/ad.md`. |

Protocols in `../replicell-data/multicase-v1/protocols/` are frozen before any
run. Do not edit them; the scripts check them against the run.

## Sources

Download inputs yourself from the original providers, under their own terms.
This repository does not redistribute them.

| Case | Source |
|---|---|
| IPF reference | Adams et al., *Sci Adv* 2020, Fig. 2B, [Data S7](https://pmc-oa-opendata.s3.amazonaws.com/PMC7439502.1/aba1983_Data_S7.txt) and [Data S12](https://pmc-oa-opendata.s3.amazonaws.com/PMC7439502.1/aba1983_Data_S12.txt) |
| IPF target | Habermann et al., [GSE135893 cell annotations](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135893/suppl/GSE135893_IPF_metadata.csv.gz), IPF and controls only |
| AD signature | Mathys et al., *Nature* 2019, [MOESM4 workbook, Mic, first contrast](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1195-2/MediaObjects/41586_2019_1195_MOESM4_ESM.xlsx) |
| AD data | SEA-AD DLPFC, [CELLxGENE H5AD](https://datasets.cellxgene.cziscience.com/a3092416-4409-4805-aacb-be6fab3d9fb4.h5ad), subset to microglia/PVM |

## Commands

Run from the repository root. Use **new** output paths outside the checkout
(a file for `t2d_study`, directories for the other Python commands). For a
rerun use a fresh workspace with copies of the frozen `protocols/` and `inputs/`.
Keep the existing T2D results and the original offline report in place.

```bash
set -eu
umask 077
D=../replicell-data/multicase-v1
mkdir -p "$D/cases"

# T2D: export the frozen study (no refit)
.venv/bin/python -m replicell.t2d_study --data ../replicell-data \
  --mapping ../replicell-feasibility/FEATURE_MAPPING.tsv \
  --protocol ../replicell-feasibility/STUDY_PROTOCOL.md \
  --output $D/cases/t2d.json

# IPF: original published comparison, then a distinct transport test
../replicell-r/env/bin/Rscript --vanilla stats/adams_reference.R \
  $D/inputs/Adams_S7.txt $D/inputs/Adams_S12.txt $D/cases/adams-reference.tsv
.venv/bin/python -m replicell.ipf \
  --metadata $D/inputs/GSE135893_IPF_metadata.csv.gz \
  --protocol $D/protocols/ipf.md --output $D/cases/ipf

# AD: prepare inputs, then fit in R (stats/ad_fit.R)
.venv/bin/python -m replicell.ad_inputs \
  --h5ad ../replicell-data/sea-ad-audit/dlpfc_microglia_pvm.h5ad \
  --source $D/inputs/Mathys_MOESM4.xlsx \
  --protocol $D/protocols/ad.md --output $D/ad-prepared
.venv/bin/python -m replicell.ad_study --prepared $D/ad-prepared \
  --protocol $D/protocols/ad.md \
  --rscript ../replicell-r/env/bin/Rscript --output $D/cases/ad

# Offline site
.venv/bin/python -m replicell.studies \
  --study $D/cases/t2d.json --study $D/cases/ipf/study.json \
  --study $D/cases/ad/study.json --web web/studies \
  --output ../Replicell-studies
cp ../Replicell-local/Replicell.html ../Replicell-studies/T2D.html
```

The last step places the frozen T2D report beside the generated site; it is
copied unchanged.

Intervals are nominal, two-sided 95% intervals within each case. Holm adjustment
is reported separately across the IPF and AD primary tests. T2D was already
analysed. Do not pool effect sizes or infer a platform-wide success rate.

## Fourth case: colorectal cancer (CRC)

A later, separate case. The three-case commands above stay as they are; the CRC
steps below add a fourth study and build a separate site. Use fresh output
paths for reruns. In the combined CSV, `paired=true` means `n_case` and
`n_control` count the same people: do not add them.

| Case | Question | Status |
|---|---|---|
| CRC | Is the share of CD19+CD20+ B cells among immune cells lower in tumour than in matched normal mucosa? | Paired analysis, bound to `crc-v1/protocol.md`. |

The mean paired difference was −5.77 percentage points (95% CI −11.11 to
−0.43; nominal two-sided p = 0.036). The direction persisted in both sites,
but the KUL3-only interval included zero. Including the KUL3 tumour border or
requiring at least 100 immune cells in each sample also produced intervals
that included zero. This is a sampling-sensitive directional result.

The protocol is in `../replicell-data/crc-v1/protocol.md`, written before
target proportions or differences were calculated (local and retrospective,
not blinded, not publicly preregistered). Do not edit it.

### CRC sources

| Role | Source |
|---|---|
| Reference | Pelka et al., *Cell* 2021, doi [10.1016/j.cell.2021.08.003](https://doi.org/10.1016/j.cell.2021.08.003), [Supplemental Table 2 (mmc2.xlsx)](https://ars.els-cdn.com/content/image/1-s2.0-S0092867421009454-mmc2.xlsx), sheet C |
| Target, SMC | Lee et al., *Nat Genet* 2020, doi [10.1038/s41588-020-0636-z](https://doi.org/10.1038/s41588-020-0636-z), [GSE132465 cell annotations](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz) |
| Target, KUL3 | Lee et al. (same study), [GSE144735 cell annotations](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144735/suppl/GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz) |

Only public cell annotations are used, not count matrices. The protocol records
SHA-256 hashes for all three files.

### CRC commands

```bash
set -eu
umask 077
D=../replicell-data/multicase-v1
C=../replicell-data/crc-v1

# Reference directions from Pelka Supplemental Table 2
.venv/bin/python -m replicell.crc_reference \
  --source $C/inputs/Pelka_mmc2.xlsx --output $C/reference.json

# Paired tumour-vs-normal test in Lee SMC + KUL3
.venv/bin/python -m replicell.crc \
  --smc $C/inputs/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz \
  --kul $C/inputs/GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz \
  --protocol $C/protocol.md --output $C/results

# Four-case offline site (new output; the three-case site is kept)
.venv/bin/python -m replicell.studies \
  --study $D/cases/t2d.json --study $D/cases/ipf/study.json \
  --study $D/cases/ad/study.json --study $C/results/study.json \
  --web web/studies --output ../Replicell-four
cp ../Replicell-local/Replicell.html ../Replicell-four/T2D.html
```

As before, the frozen T2D report is copied unchanged.

### CRC caveats

- **Directions, not effect size.** Pelka reports lower median cB1/cB2/cB3
  frequencies in MMRp and MMRd tumours than in normal tissue; not every
  contrast passed FDR. The case tests only that direction. Medians are not
  summed and no combined original B-cell effect is claimed.
- **Proxy.** CD19+CD20+ B among T, B, myeloid and mast cells is an annotation
  proxy for non-plasma B cells, not a one-to-one match to the Pelka clusters.
- **One primary test, outside Holm.** A paired two-sided t-test on 16 pairs
  (10 SMC, 6 KUL3; df 15, nominal α .05, 95% CI). It is a single later
  hypothesis and does not join or change the IPF/AD Holm family. No combined
  platform test.
- **Limited precision and transport.** Small samples, different sampling and
  dissociation, possible MMR mix, annotation uncertainty, paired-sample
  selection and compositional dependence. The two Lee cohorts share a pipeline;
  distinct recruitment (USA vs South Korea and Belgium) supports but cannot
  prove independence from Pelka. No inference on treatment, absolute immune
  density, transcription or cause.
- Sensitivity analyses (per site, ≥100 immune cells, KUL3 core+border, no
  Unknown subtypes) are descriptive only.

## Data handling

- Study JSON and the site hold aggregate results only. No donor-level data,
  identifiers or pseudonyms appear in these docs or in the site.
- Keep `$D`, `$C`, prepared inputs, `../Replicell-studies` and
  `../Replicell-four` private and local.
- There is no plan to publish, upload or redistribute any dataset or derived
  file. Source links above point to the original providers.

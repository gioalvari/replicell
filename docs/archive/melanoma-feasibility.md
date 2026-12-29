# Melanoma and checkpoint blockade — feasibility, 23 December 2026

**Hold: no clinical fit performed.** We did not verify two independent, usable
replication cohorts. This is a data and design decision, not a negative result
about TCF7, and not a claim that no eligible studies exist.

## Target question

In advanced cutaneous melanoma, before starting anti-PD-1 monotherapy, is a
prespecified memory-like versus exhausted CD8 T-cell expression score higher
in responders (patient-level RECIST CR/PR) than nonresponders (SD/PD)?
Use intratumoural CD8 cells, one independent baseline observation per patient.
This is an association among treated patients, not an estimate of treatment
benefit or a clinical classifier. A log-CPM contrast is a **new proxy**, not
the original ratio of cell-state frequencies or an immunofluorescence assay.

## Evidence reviewed

| Source | What is available | Why it cannot yet be pooled |
|---|---|---|
| [Sade-Feldman et al., Fig. 2 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6641984/) · [GSE120575](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120575/suppl/) | 48 biopsies from 32 patients, mixed regimens and time points. CD8_G vs CD8_B state discovery. The public expression supplement is labelled TPM. | Source of the hypothesis, not an independent test. Fig. 2 uses lesion response. The independent Fig. 3 assay is immunofluorescence. Do not round TPM into counts. |
| [Jerby-Arnon et al.](https://doi.org/10.1016/j.cell.2018.09.006) · [GSE115978](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115978/suppl/) | Counts and cell annotations; 16 sample labels marked Tirosh and 16 new. The published resistance program concerns malignant cells. | Treatment-naive versus post-treatment is not pretreatment clinical response. No response column in the inspected annotation table; Tirosh is not an extra independent study. |
| [Pozniak et al.](https://doi.org/10.1016/j.cell.2023.11.037) · [KU Leuven deposit](https://api.datacite.org/dois/10.48804/GSAXBN) | The deposit describes tumour microenvironment counts before and early during therapy, CC BY-NC-SA 4.0. | Metadata only: cell-to-patient link, CD8 labels, baseline treatment and patient outcomes in Table S1 not verified. Do not bundle these data with the software. |
| [GSE308434](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE308nnn/GSE308434/suppl/) | 42 sequential tumour biopsies from 34 patients, mixed therapies. Nuclear counts and other assay files are listed. | No response field or CD8 assignment in the inspected GEO metadata. GSE308433 and GSE308435 are complementary assays, not additional cohorts. Nuclear and whole-cell scores require a transportability review. |

Parsing the small Sade-Feldman GEO metadata file yielded 19 baseline labels,
12 marked anti-PD-1 alone (4 R, 8 NR). Stripping time prefixes across all
samples left 37 distinct codes, not the paper's 32 patients. These are **not**
verified patient denominators. Resolve against the study's sample key and
supplement, never by attempting demographic re-identification.

## Reopening criteria

1. Obtain permitted count matrices and explicit cell, specimen, baseline and
   patient links. Confirm cutaneous subtype, regimen, response definition and
   eligible independent patient counts per group after CD8 QC. Do not pool
   lesions as people or silently mix baseline and on-treatment samples.
2. Freeze gene directions from the source supplement, a CD8 definition not
   fitted to response, handling of multiple baseline lesions, common covariates
   and missing-data rules. Review assay compatibility and precision before
   any expression contrast. Exclude the discovery cohort from synthesis.
3. Check shared patients, recruitment sites and source datasets independently
   of local IDs. Two suitable external cohorts allow a side-by-side report;
   v0.5 requires at least three comparable cohorts to pool estimates.

This was a targeted public-source audit, not a systematic review. No controlled
data were requested. No expression matrix from these studies was analysed.

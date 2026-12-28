# Protocol: heart fibroblasts in dilated cardiomyopathy

Written on 23 December 2026, before any expression score was computed in the
target cohort. It is not a formal preregistration. Before writing it we had read
the signature tables and the target's donor metadata, cell counts and gene
names. We knew that both studies report fibroblast changes, so a positive result
is expected. The purpose is a rerunnable example, not a discovery.

## Question

Do genes that change in heart fibroblasts in dilated cardiomyopathy (DCM) in one
study change in the same direction in independent people?

## Signature

- Source: Koenig et al. 2022, https://doi.org/10.1038/s44161-022-00028-6,
  Supplementary Table 21, sheet "Fibroblasts" (CC BY 4.0). Pseudobulk DESeq2 on
  nuclei from the left ventricle, 13 DCM and 25 non-diseased donors, St. Louis.
- Rule: adjusted p < 0.05 and absolute log2 fold change > 1. The fold-change
  cut-off is ours. Positive means higher in DCM.
- Symbols are mapped to Ensembl IDs with Ensembl release 84, matching the
  GRCh38-1.2.0 reference named in the paper. Symbols without exactly one ID are
  dropped, as are genes absent from the target. Nothing is imputed.

## Target

- Reichart et al. 2022, https://doi.org/10.1126/science.abo1984, "DCM/ACM heart
  cell atlas: Fibroblasts", CELLxGENE version
  `9b7c7203-91cd-4e87-aff7-92ed572307dc` (CC BY 4.0). Raw counts.
- Kept: DCM and normal, left ventricle, 10x 3' v3, adults. The v2 chemistry was
  used only for controls. All children have DCM, so they have no comparable
  controls.
- One pseudobulk profile per donor. No donor is dropped for low cell number.

## Analyses

Outcome: mean of the up genes minus mean of the down genes (TMM, log2 CPM).
Model: DCM versus control, adjusted for age (midpoint of the published decade)
and sex, HC3 95% confidence intervals. The primary analysis alone gives the
verdict; expected direction positive.

Sensitivity analyses, all reported and not corrected for multiple testing:

1. **Fibroblast-specific genes:** without genes that also pass adjusted p < 0.05
   in the same direction in any other cell type of the source study. This
   removes possible RNA contamination, and also real changes shared by cell types.
2. **Without American donors:** the source cohort is from St. Louis. The papers
   give no sign of shared donors, but we cannot check individuals.
3. **With children:** age set to 10 years for both paediatric bands.
4. **No covariates.**

The random-gene-set, cell-number and depth checks are reported for each analysis.

## Rules

`locks.json` fixes the input file and the five audited inputs. Results are
published whatever they show. Any later change is listed below, with the reason.

## Changes

- **Version 0.9, 28 December 2026, after the results were known.** The software now
  subtracts the score of similar background genes and uses HC2 standard errors with
  Satterthwaite degrees of freedom. The change was tested separately
  ([protocol](../../validation/verdict/PROTOCOL.md)), not chosen on this example.
  Inputs, analyses and verdicts are unchanged; the primary estimate moved from
  1.26 (0.97 to 1.55) to 1.27 (0.98 to 1.55).

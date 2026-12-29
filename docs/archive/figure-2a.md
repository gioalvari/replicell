# Figure 2A: beta-cell T2D vs ND differential expression

This guide repeats the beta-cell T2D vs non-diabetic (ND) edgeR analysis behind
Figure 2A of Bandesh et al. (*EMBO J* 2026,
[doi:10.1038/s44318-026-00744-w](https://doi.org/10.1038/s44318-026-00744-w))
from the authors' public pseudobulk object, and compares it with the published
tables. Keep all inputs and outputs in a private directory outside the
repository. No data are copied into this repository.

## Scope

- This reproduces the analysis **from the authors' pseudobulk counts to the
  figure**. It does not start from FASTQ files.
- It reuses the target cohort. It is **not** an independent cohort.
- The full refit applies Benjamini–Hochberg (BH) over all 22,492 tested genes.
  The Replicell secondary analysis (`secondary.tsv`) applies BH over its 78
  mapped genes only, so the FDR values of the two are not interchangeable.

## Inputs

| File | Source | SHA-256 |
|---|---|---|
| `Rmarkdown.zip` (Bandesh et al., CC BY 4.0) | Zenodo record [14656366](https://doi.org/10.5281/zenodo.14656366), `https://zenodo.org/records/14656366/files/Rmarkdown.zip` | `08ce9e4e140fda6b51e01847fda5ae4eabac3988754e18994beb063fc5efea95` |
| `Rmarkdown/BetaPseudobulk.rds` (extracted) | from the zip above | `ea16aa84ac8bdd8c38f650aa640db95702031b8b48f9b0cdfeba62529420f923` |
| `44318_2026_744_MOESM10_ESM.xlsx` (Dataset EV7) | `https://pmc-oa-opendata.s3.amazonaws.com/PMC13226668.1/44318_2026_744_MOESM10_ESM.xlsx` | `5e45f894018f012dd797d50d0e86b1a3c9f825486e073209e9b7182292c8aa3b` |
| `44318_2026_744_MOESM20_ESM.zip` (figure source data) | `https://pmc-oa-opendata.s3.amazonaws.com/PMC13226668.1/44318_2026_744_MOESM20_ESM.zip` | `49e658ef227883305ee1a803c916df38785a41e40428aa6ba04f78550ffec4a7` |
| `Figure 2/A/FIGURE 2A.xlsx` (extracted) | from the zip above | `1b873234e0b540bc3e28bacc1d9f97f160b3cb7aa3e37887f917c2bed07a1c3a` |

Also check the zip against the MD5 checksum that Zenodo lists for the record.
Extract only the named members, into a new private directory:

```bash
D=/path/to/private/bandesh        # new, private directory
shasum -a 256 "$D"/Rmarkdown.zip "$D"/44318_2026_744_MOESM10_ESM.xlsx \
  "$D"/44318_2026_744_MOESM20_ESM.zip
unzip -n -j "$D"/Rmarkdown.zip 'Rmarkdown/BetaPseudobulk.rds' -d "$D"
unzip -n -j "$D"/44318_2026_744_MOESM20_ESM.zip 'Figure 2/A/FIGURE 2A.xlsx' -d "$D"
shasum -a 256 "$D"/BetaPseudobulk.rds "$D/FIGURE 2A.xlsx"
```

## Software

The primary reproduction used R 4.1.3 with Bioconductor 3.13: edgeR 3.34.1,
limma 3.48.3, locfit 1.5-9.12 and Rcpp 1.1.2. The authors' supplementary HTML
report (`Pipeline_html.html`) lists R 4.4.2, **edgeR 4.2.2** and limma 3.60.6.
For the sensitivity check we matched the latter two on R 4.5.3, not R 4.4.2.
Run each version with its own library and a new output directory. The version
argument checks the installed package; it does not install or switch it.

Every command below refuses to overwrite an existing output.

## 1. Published reference (Python)

Checks the hashes, the threshold (FDR < 0.05, |log2FC| ≥ 0.585) and the EV7
selections against the BLUE/PURPLE sheets of Figure 2A. It writes `ev7.tsv` and
`manifest.json`.

```bash
uv run --frozen python -m replicell.fig2a_reference \
  --ev7 "$D"/44318_2026_744_MOESM10_ESM.xlsx \
  --panel "$D/FIGURE 2A.xlsx" \
  --output /path/to/private/new-ev7
```

EV7 reports the old symbol `MARCH11`. The panel reports `MARCHF11`, its current
HGNC symbol ([HGNC:33609](https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/HGNC:33609)).
The manifest lists this pair as a discrepancy and does not merge them.

## 2. edgeR refit (R)

`stats/bandesh_refit.R` transcribes `edgeR_fun` (`functions.R`, lines 226–271
of the Zenodo archive). It never sources the authors' code. It checks the
input hash before reading the RDS file and checks the edgeR version before
fitting. It writes `refit.tsv` (`gene,log2fc,p_value,fdr,selected`, with
selected meaning |log2FC| ≥ 0.585 and FDR ≤ 0.05) and `manifest.txt`.

```bash
Rscript --vanilla stats/bandesh_refit.R "$D"/BetaPseudobulk.rds 3.34.1 \
  /path/to/private/new-refit
```

## 3. Comparison (Python)

Aligns genes by exact symbol, or by exact `ENSG:SYMBOL` pair, with no aliases.
Reports coverage, log2FC correlation, p-value and FDR differences beyond
publication rounding, counts under each cutoff, and overlap and sign of the
selected genes. It also reports the five exploratory genes against the
Replicell `secondary.tsv`.

```bash
uv run --frozen python -m replicell.fig2a_compare \
  --ev7 /path/to/private/new-ev7/ev7.tsv \
  --refit /path/to/private/new-refit/refit.tsv \
  --secondary /path/to/private/robustness-run/secondary.tsv \
  --output /path/to/private/new-compare
```

## 4. Volcano plot (R)

Create the private plot directory first. The plot only needs base R graphics.

```bash
Rscript --vanilla -e '
source("stats/R/fig2a_plot.R")
tab <- read.delim("/path/to/private/new-refit/refit.tsv", quote = "", stringsAsFactors = FALSE)
plot_fig2a(tab, "/path/to/private/new-plot/fig2a",
           "Bandesh et al. (2026) | Replicell refit, edgeR 3.34.1 | Zenodo 14656366",
           fc_threshold = 0.585)'
```

The command writes `fig2a.png` and `fig2a.pdf`. It does not overwrite existing
files.

## Results with the listed versions

- 22,492 genes tested. 746 have FDR < 5%, and 511 remain after
  |log2FC| ≥ 0.585: 316 up and 195 down.
- All 511 genes match the published selection in membership and direction.
- The largest absolute difference in log2FC from EV7 was below 4 × 10⁻⁸.
  The edgeR 4.2.2 check gave the same selection. With edgeR 4.10.7 and limma
  3.68.5 on R 4.5.3, the same inputs and method yielded 536 selected (510
  shared, 26 additional, one lost). These are environment comparisons,
  not evidence isolating a single package as the cause.
- FTSJ3, RINT1, COASY, SLC35A2 and SLC31A1 (all up in Elgamal et al., 2023,
  [Supplementary Table 9](https://doi.org/10.2337/figshare.23925765)) are all
  negative (T2D − ND). None reaches FDR < 0.05 or |log2FC| ≥ 0.585.

### Exploratory sign check

All effects are log2(T2D / ND). The last column is BH over all 22,492 tests.

| Gene | Elgamal Table 9 | Replicell secondary | Bandesh refit (3.34.1) | Refit FDR |
|---|---:|---:|---:|---:|
| FTSJ3 | +0.8862 | -0.2501 | -0.3049 | 0.0743 |
| RINT1 | +0.8551 | -0.2368 | -0.2199 | 0.3263 |
| COASY | +0.5318 | -0.2308 | -0.2915 | 0.0736 |
| SLC35A2 | +0.5912 | -0.3041 | -0.3060 | 0.2407 |
| SLC31A1 | +0.5594 | -0.2857 | -0.2955 | 0.2492 |

The signs persist in all three environments. This does not establish a
between-cohort interaction. The five genes were selected after observing the
Replicell results; they are not an independent family of five new tests.

## Citation

Bandesh et al., *EMBO J* 2026, doi:10.1038/s44318-026-00744-w; Dataset EV7 and
figure source data (PMC13226668). Code and pseudobulk data: Zenodo,
doi:10.5281/zenodo.14656366 (CC BY 4.0). Elgamal et al., *Diabetes* 2023,
doi:10.2337/db23-0130.

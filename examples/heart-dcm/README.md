# Heart fibroblasts in dilated cardiomyopathy

Do genes that change in heart fibroblasts in one study change in the same
direction in other people? The rules are in [PROTOCOL.md](PROTOCOL.md), committed
before the first fit. The published output is [results.json](results.json).

## Run it

You need the [normal installation](../../README.md#install-without-docker),
1 GB of disk and about 8 GB of memory. From the repository root:

```bash
uv run --frozen --extra anndata python examples/heart-dcm/run.py --rscript /path/to/Rscript
```

The script downloads the data to `~/.cache/replicell`, checks the file, repeats
the five analyses and stops with an error if a result differs from ours.

## Results

| Analysis | Patients / controls | Genes up / down | Difference (95% CI) |
|---|---|---|---|
| **Primary** | 44 / 12 | 408 / 279 | **1.27 (0.98 to 1.55)** |
| Only genes not shared with other cell types | 44 / 12 | 113 / 101 | 1.16 (0.87 to 1.45) |
| Without American donors | 39 / 12 | 408 / 279 | 1.22 (0.95 to 1.49) |
| With children | 50 / 12 | 408 / 279 | 1.27 (0.99 to 1.54) |
| No covariates | 44 / 12 | 408 / 279 | 1.26 (0.98 to 1.54) |

The difference is in log2 units, averaged over the signature. In every analysis
the interval is above zero and none of 2,000 random gene sets reaches the
signature. Patients and controls have similar cell numbers and depth.

## What it does not show

- **Not a discovery.** Both studies had already reported fibroblast changes.
- **Not a cause.** Patients had end-stage disease and treatment; controls were
  organ donors. Tissue handling and drugs may explain part of the difference.
- **Few controls:** 12.
- **Contamination is reduced, not excluded.** Many genes also change in heart
  muscle cells. The second analysis removes them and still agrees.
- **Independence** rests on the published cohort descriptions. We cannot check
  individual donors.
- `locks.json` and `results.json` were regenerated for version 0.9, which changed the
  score and the interval ([why](../../validation/verdict/README.md)). The inputs and
  verdicts are the same as in the first run; its primary estimate was 1.26 (0.97 to 1.55).
- The random gene sets do not reproduce how disease genes move together, so
  beating them is a low bar for a list this long.

## Files and sources

- `signature.tsv`, `signature-specific.tsv`, `signature-genes.csv`: derived from
  Supplementary Table 21 of [Koenig et al. 2022](https://doi.org/10.1038/s44161-022-00028-6),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We filtered the
  table and added Ensembl IDs; `make_signature.py` repeats this.
- Target: [Reichart et al. 2022](https://doi.org/10.1126/science.abo1984), via
  [CELLxGENE](https://cellxgene.cziscience.com/collections/e75342a8-0f3b-4ec5-8ee1-245a23e0f7cb),
  CC BY 4.0. Downloaded by the script, not stored here.

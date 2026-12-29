# Can Replicell say no? A contested Alzheimer signature: protocol

Written and committed before any comparison in the test cohort.

## Why

The heart example is a success. A useful tool must also be able to say that a signature
does **not** replicate. We looked for a published case where that outcome was plausible,
without knowing the answer.

[Mathys et al. 2019](https://doi.org/10.1038/s41586-019-1195-2) reported 1,031 genes
changed in Alzheimer's disease, in six brain cell types from 48 people. Their main test
treated cells as independent; a second model accounted for donors.
[Murphy et al. 2023](https://doi.org/10.7554/eLife.90214) argued that most of these genes
are false discoveries: counting people instead, they found 26. A reviewer replied that some
could be real but missed for lack of power. Neither paper tested the lists as signatures
in a large independent cohort, which is what we do here.

## Data

- **Mathys lists** ([mathys.tsv](mathys.tsv)): the genes reported by both of their models,
  with their direction, taken from the copy published by Murphy et al. (Nature's
  supplement was not reachable). 1,081 of 1,115 gene and cell-type pairs were mapped.
- **Test cohort:** Lee et al. 2026, MSSM cohort (Mount Sinai), prefrontal cortex, 10x 3' v3
  nuclei. The Mathys brains came from Rush University: a different source.
  100 people with Alzheimer's disease and 100 controls, drawn at random (seed 20261229)
  from people aged 70 or more, with no other recorded diagnosis and at least 50 nuclei in
  every cell type. 200 donors is the software's maximum.
- **Comparison lists** ([comparison.tsv](comparison.tsv)): made from the RADC cohort of
  Lee et al. (79 patients, 24 controls, also from Rush, so some people may be the same as in
  Mathys et al.), counting people, with edgeR adjusted for age and sex. Each has as many
  "up" and "down" genes as the Mathys list: the smallest p-values, significant or not.
  Only 97 of the 1,081 have an FDR below 5%, because there are few controls. If these
  lists replicate and the Mathys lists do not, poor test data are not the explanation.

## Analysis

Replicell 0.9.0, patients minus controls, adjusted for age, sex and European ancestry.
One analysis per cell type and list: 12 in all. Excitatory neurons are the main one,
because they hold 68% of the Mathys genes. Protein-coding genes and all listed genes are
kept, to stay within the software's size limit.

**Expected difference:** mean published log2 change of the "up" genes minus that of the
"down" genes. It is a generous reference: discovery studies overstate changes, and
our score shrinks changes of weakly expressed genes. So we ask only for half of it.

| Reading | Rule |
|---|---|
| Supported | verdict "supported", and the interval reaches half the expected difference |
| Supported, much smaller | verdict "supported", but the whole interval is below half |
| Not replicated | verdict not "supported", and the whole interval is below half |
| Inconclusive | verdict "inconclusive", and the interval reaches half |

An "opposite" verdict also counts as not replicated. The random-gene check is
reported beside each verdict but does not change the reading.

**Everything is published**, whatever the outcome. If no list is "not replicated", this is
not the example we were looking for, and the README will say so. We will not change
donors, genes or rules to obtain a failure.

## Known limits, stated in advance

- Mathys et al. compared more with less Alzheimer pathology, some without dementia. We
  compare diagnosed patients with controls. The contrast is similar, not identical.
- With 12 analyses, one false "supported" in either direction would not be surprising.
- Inhibitory neurons have only 2 "up" genes, so that score is unstable.
- Batches, time from death to freezing and drugs are not available in the file.
- A failure would concern the list as a signature in this cell type. It would not show that
  each gene is wrong, or that there is no Alzheimer signal in these cells.

**What was seen before this commit:** donor and nuclei counts, the gene lists, and the
results of making the comparison lists in RADC. No case-control difference was computed
in the test cohort.

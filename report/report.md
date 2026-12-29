---
title: "Replicell: testing a published gene signature in independent single-cell data, with measured error rates"
author: Giordano Alvari
date: "Technical report, software version 0.9.0, 29 December 2026"
abstract: |
  Single-cell studies often report a gene signature: genes that rise or fall in a
  disease within one cell type. Replicell is open-source software that tests such a
  signature in other people. It gives each donor one score, compares cases with
  controls, and returns "supported", "opposite" or "inconclusive". We describe the
  method and apply it to heart fibroblasts in dilated cardiomyopathy: a signature
  from one study was supported in a second one (44 patients, 12 controls; difference
  1.27 log2 units, 95% interval 0.98 to 1.55). We then measured how often the method
  errs, by splitting 44 real patients at random. The interval excluded zero in 3% to
  5% of comparisons with no true difference, against an expected 5%. With six donors
  per group, however, it found a clear difference only 44% of the time. On the same
  patients, a common test on single nuclei gave false alarms in more than 90% of
  comparisons. The
  simulations exposed defects when cell numbers differ between groups: false
  alarms reached 42% in a secondary check and 21% in the verdict for paired samples.
  Version 0.8 brought these rates to 6.8% or less, and version 0.9 made the main verdict
  less cautious and less sensitive to uneven cells. We then repeated the test, unchanged,
  on blood monocytes from 92 healthy adults and 132 women with lupus: false alarms were
  3% to 6%, within the limits fixed in advance. Finally, we tested a contested Alzheimer
  signature in 200 people: the main list was supported, but at about one eighth of the
  published size, and two of six lists did not replicate.
---

# Why this is needed

Thousands of cells from ten people are still ten people. Treating cells as
independent replicates produces many false discoveries
[@Squair_2021; @Zimmerman_2021], and summing the cells of each donor before testing
is an established remedy [@Crowell_2020]. Two further questions arise when a
published signature is tested in new data.

- **Is the result particular to these genes?** In breast cancer, most random
  signatures of more than 100 genes were associated with outcome [@Venet_2011].
- **Could the groups differ for technical reasons,** such as fewer cells or fewer
  reads in patients?

Replicell puts these checks next to the main result, and states how often the whole
procedure is wrong. None of the statistical parts is new. The contribution is their
combination in one locked, rerunnable procedure, and the measurement of its errors.

# Method

**Input.** Raw counts for one cell type, a table of donors and a signature whose
genes are marked up or down. The software checks the inputs and shows a summary with
a hash. The analysis runs only if the inputs still match that hash.

**Score.** Counts are summed per donor, normalised with TMM [@Robinson_2010] in edgeR
[@Robinson_2009], and converted to log2 counts per million, $y_{gi}$ for gene $g$ and
donor $i$, with a prior count of 2. With $U$ up genes and $D$ down genes, the score is

$$s_i = \frac{1}{|U|}\sum_{g \in U} y_{gi} - \frac{1}{|D|}\sum_{g \in D} y_{gi}.$$

For different people, each $y_{gi}$ is taken relative to the mean, in the same donor, of
the other genes with similar average expression (up to 20 groups of genes). A shift
that affects all such genes, for example because a donor has few cells, cancels.

**Verdict.** For different people, a linear model compares the scores of cases and
controls, with up to five covariates. The 95% interval uses HC2 standard errors
[@Long_2000; @Zeileis_2020] and a *t* distribution with Satterthwaite degrees of freedom
[@Pustejovsky_2018], which stay reliable when groups are small, unequal or differently
variable. At least four donors per group and
three residual degrees of freedom are required. For two samples of the same person,
the test is a one-sample *t* test on the differences, with at least six pairs. The
result is "supported" if the whole interval lies on the expected side of zero,
"opposite" if it lies on the other side, and "inconclusive" otherwise.

**Checks beside the verdict.** They never change it.

- *Random genes.* The analysis is repeated on 2,000 random sets with the same number
  of genes at matched expression levels, similar to the control genes used by
  Tirosh et al. [-@Tirosh_2016]. The one-sided p-value is the share of sets, counting the signature
  itself, whose *t* statistic is at least as extreme in the expected direction. This
  compares genes, not people. Because genes vary together, such comparisons can
  overstate the evidence [@Goeman_2007; @Wu_2012], so we treat it as descriptive.
- *Cells and reads.* Medians per group, a warning when they differ by a factor of 1.5
  or more, and, for different people, the estimate adjusted for each.
- *Robustness.* Leaving out one donor at a time, and other covariate choices.

**Several cohorts.** From three cohorts up, estimates are combined with a
random-effects model [@Paule_1982] and modified Knapp-Hartung intervals
[@Knapp_2003; @Roever_2015]. Two cohorts are shown side by side only.

# Example: heart fibroblasts

We took the genes that change in fibroblasts in dilated cardiomyopathy in
@Koenig_2022 (adjusted p below 0.05 and a change of more than 1 log2 unit: 714 genes)
and tested them in the left ventricle of adults from @Reichart_2022, obtained from
CELLxGENE [@CELLxGENE_2024]. Of these, 687 genes were available. The model adjusts
for age and sex.

{{heart}}

The signature is supported (Figure 1), and none of the 2,000 random sets reached it.
Patients and controls had similar numbers of nuclei (median 653 and 623). The result
barely changes in the four planned sensitivity analyses. One of them removes genes
that also change in other cell types, which could reach fibroblast profiles through
RNA contamination.

This is a demonstration, not a discovery. Both studies had already reported
fibroblast changes, so we expected a positive result. Patients had end-stage disease
and treatment, while controls were organ donors, so drugs and tissue handling may
explain part of the difference. There are only 12 controls.

**A case with a warning.** In type 2 diabetes, a 79-gene beta-cell signature
[@Elgamal_2023], with 78 genes available, was supported in 17 patients and 17
controls from @Bandesh_2026: 1.32 (0.90 to 1.74). But 11% of random sets would also
have been "supported", and patients had about half as many cells (median 1,311
against 2,566). After adjusting for cell number the estimate was 1.16 (0.65 to 1.67).
No random set reached the signature. Unlike the heart example, this one cannot be
rebuilt from public files alone, because the rights to one input are under review.

# How often is it wrong?

This section and the next two describe versions 0.7 and 0.8, on which the studies were
run. Their results led to the current version, tested further below.

We used only the 44 heart **patients** and split them at random into "cases" and
"controls". Any difference found is then an error, while real variation between
donors, age, sex and sequencing depth are kept. Each scenario was repeated 2,000
times with the same R functions that users run. To create a true difference, we
removed reads at random from the up genes of controls and the down genes of cases.

{{calibration}}

**False alarms are fewer than expected** (Table 1). "Supported", which also requires
the expected direction, occurred in 1.0% to 2.3% of repeats against an expected 2.5%.
Pooling cohorts was more cautious still: the interval excluded zero in none of 2,000
repeats with three cohorts and in 1.2% with five.

{{power}}

**Small studies miss a lot** (Figure 2). With six donors per group, the larger
difference was found 35% of the time and the smaller 9%. "Inconclusive" in a small
study therefore says very little, and must not be read as a failed replication. When
there was a true difference, the intervals contained the average estimate in 96% to
98% of repeats.

**The random-gene check does not reduce false alarms.** Without a true difference,
almost every result that was wrongly "supported" also passed it. It answers a
different question: whether these genes stand out from others.

# Compared with existing methods

We ran other methods on the same kind of random splits, again under a protocol fixed
beforehand, and without adjusting for age and sex. Five methods ask whether the groups
differ: Replicell; an ordinary *t* test on its score; scanpy's per-nucleus gene score,
which follows Tirosh et al. [-@Tirosh_2016], tested across nuclei or averaged per donor;
and `fry` from limma [@Ritchie_2015]. Three ask whether these genes stand out from
others: the random-gene check and two settings of `camera` [@Wu_2012].

{{methods}}

**Testing nuclei as if they were people fails** (Table 2). It raised false alarms in more
than 90% of comparisons, and once all methods were set to the same false-alarm rate it
was also the worst at finding true differences. `camera` with its default setting had a
similar problem, because the default assumes that genes in a set vary almost
independently. Estimating the correlation from the data largely solved it.

**Replicell found more than `fry` and the averaged nucleus scores,** but it is slightly too
cautious: an ordinary *t* test on its own score found 53% of differences instead of 49%,
with false alarms close to 5%. That test had a small excess (6.3%) with uneven nuclei.

**One further weakness appeared.** With 50 against 200 nuclei, Replicell's total was 5.4%,
but 4.5% was in one direction, where 2.5% is expected: the group with fewer nuclei looked
lower. The verdict between different people is therefore not immune to the shift
described in the next section.

The comparison has limits of its own. Every gene changed by the same amount, which suits
methods that average genes. limma's usual filter kept fewer than half of the signature
genes. And we wrote both the software and the comparison.

# A defect, and its correction

The last row of Table 1 showed a serious problem in version 0.7. With 50 nuclei per donor in one group
and 200 in the other, the random-gene check raised a false alarm in 31% of repeats.

**Cause.** With few cells, many genes have zero, one or two reads, and the logarithm
distorts low counts. This is a known effect: averages of log-transformed values can
differ between groups that differ only in coverage [@Lun_2018], and no transformation
fully solves the problem of small counts [@Warton_2017]. Here the shift was
about 0.04 log2 units with 50 against 200 nuclei, which has only a small effect on
a comparison between different people. Two parts of the software were
nevertheless sensitive to it.

- Random gene sets vary very little between donors, so a tiny shared shift looked
  large for them but not for the signature.
- Two samples of one person are very similar, so the shift alone could produce a
  verdict. We found this only while studying the first problem. It was the more
  serious of the two, because it affected the main result.

**Correction.** The random-gene check now subtracts the average shift of the random
sets. For pairs, reads are removed at random from the deeper sample until both have
the same total, and the random-gene check is switched off when cells or reads are
uneven. The verdict between different people did not change in this version.

{{defect}}

After the correction, no result that the software still shows had a false-alarm rate
above 6.8% (Figure 3). True
differences were found about as often as before when groups were balanced: 90.5%
against 90.3% for the random-gene check, and 69.4% against 69.9% for paired samples.
With 50 against 200 nuclei the random-gene check now finds 80% of them instead of 98%;
the earlier figure was inflated by the same shift that caused the false alarms.
Users of earlier versions should repeat paired analyses, and random-gene checks with
uneven groups.

**The first attempt failed its own test.** Our first protocol also required the
correction to work in pairs. It did not (8.2% in one direction), so by our rules it
was rejected. We then changed the rules after seeing those results, wrote a second
protocol, and tested it on new random draws. This is weaker evidence than a correction
that passes the first time. Both protocols and both sets of results are public.

# A less cautious verdict

Version 0.9 addresses the two weaknesses found in the comparison. HC2 intervals with
Satterthwaite degrees of freedom replaced HC3 intervals, which overcorrect in small
samples, and the score became relative to similar genes. We chose both in development on
the same patients, fixed the rules for adoption, and then ran both versions on the same
2,000 new random draws per scenario.

{{verdict}}

**The new version passed.** Averaged over the eight main scenarios, it found 4 points more
true differences (Table 3). False alarms stayed between 2.8% and 5.2%. With 50 against 200
nuclei, false "lower" results were 2.9%, against an expected 2.5%. With 50 against 400 they
fell from 4.5% to 3.3%, which is still a small excess. When adjusting for age and sex with
few donors, the interval remains cautious. Most of the gain comes from using the allowed
false alarms in full, not from a better ranking of results.

# A second tissue

The final version had been tuned and tested on the same heart patients. We therefore
repeated the 28 scenarios on a tissue the project had never used: blood monocytes from
92 healthy adults [@Gong_2025] and 132 women with lupus [@Perez_2022]. These are whole
cells, from other laboratories. The signature has 172 genes that change in lupus. The
method was not changed, and the limits were those already used for version 0.9.

{{blood}}

**Version 0.9 passed in both groups.** Total false alarms were 2.8% to 6.0% (Table 4).
Two of the 68 separate "higher" and "lower" rates were slightly too high, both in lupus:
3.3% and 3.2%, against an expected 2.5%. The random-gene check had no problem. The new
version again found more true differences than version 0.8: 5.0 points more in healthy
adults and 3.7 in lupus.

**The number of donors needed depends on the disease.** With six donors per group, the
same change was found 82% of the time in healthy adults and 34% in lupus, where patients
differ much more in these genes. No single minimum number of donors fits every study.

# A contested signature

A useful tool must also be able to say no. @Mathys_2019 listed genes changed in Alzheimer's
disease in six brain cell types. @Murphy_2023 argued that most were false discoveries,
because cells had been counted instead of people. We tested the lists in 100 patients and
100 controls from another brain bank [@Lee_2026], drawn at random. Excitatory neurons
were the main analysis. The rules asked for at least half of the published change.

{{alzheimer}}

**The answer was mixed.** The main list went in the published direction, but the
difference was about one eighth of the expected one (Table 5). It is also fragile:
adjusted for sequencing depth, its interval just reaches zero. The lists for microglia
and oligodendrocyte precursors did not replicate.

**We cannot blame the counting of cells.** We made lists of the same size by counting
people in a third group of brains. They shrank almost as much, and two of them did not
replicate either. The one for microglia was supported, so the test data can show a
difference in those cells. Our reference is generous, because discovery studies
overstate changes and our score shrinks those of weakly expressed genes.

**"Supported" is not "as large as published".** With 200 people even a very small
difference is supported. Users should read the estimate, not only the verdict.

# Limits

- **Narrow evidence.** The error rates come from two tissues, with one cell type and one
  main signature in each. They may differ elsewhere. Paired and pooled analyses were
  tested only on heart data.
- **Equal groups by construction.** The simulations do not include bias from drugs,
  tissue handling or cell labelling. Real case-control studies often have it, and the
  software cannot detect it.
- **No clear failure.** We do not yet have an example in which a main signature clearly
  fails. In the Alzheimer study only secondary lists did.
- **Paired data are simulated.** Pairs were either two draws of nuclei from one donor
  or two different people. No real paired study was used to measure the error rates.
  Paired estimates are also smaller when samples are shallow, so they should not be
  compared with estimates from different people.
- **Independence is assumed.** The software compares donor labels, but cannot verify
  that donors are distinct people or that two studies do not share them.
- **Protocols are not formal preregistrations.** They were committed before each run,
  but commit dates are set by the author and are not independent proof.
- **No external review yet.**

# Availability

Code, protocols, results and this report are at
<https://github.com/gioalvari/replicell> (Apache 2.0). One command downloads the
public heart data and repeats the example. An automated check repeated it on Linux and
obtained the same results as on macOS. The figures and tables are built directly from
the published result files.

AI assistants were used extensively to write the code and to draft this report, under
the author's direction. The author is responsible for the content.

Replicell is for research use only. It is not a diagnostic tool.

# References {-}

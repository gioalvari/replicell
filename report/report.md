---
title: "Replicell: does a published gene signature hold in other people?"
subtitle: "A test for single-cell data, with measured error rates"
author: Giordano Alvari
date: "Technical report, software version 0.9.3, 30 December 2026"
abstract: |
  Single-cell studies often report a gene signature: genes that rise or fall in a
  disease within one cell type. Replicell is open-source software that tests such a
  signature in other people. It gives each person one score, compares patients with
  controls, and answers "supported", "opposite" or "inconclusive". We explain it with
  a real example in heart disease, then measure how often it is wrong by splitting real
  donors at random. In two tissues, false alarms were 3% to 6% (expected: 5%). Small
  studies often miss real differences: with six people per group, a clear one was found
  34% to 82% of the time, depending on the donors. We also report a serious defect that
  these tests exposed, and how it was corrected.
---

# In brief

{{diagram}}

**What it is for.** You have a list of genes from a published study and single-cell data
from other people. You want to know whether those genes change in the same direction.

**What we found.**

- *It works on a real case.* A heart-failure signature held in 44 other patients and 12
  controls.
- *It rarely raises false alarms:* 3% to 6% of the time when there is no difference.
- *It often misses differences in small studies.* "Inconclusive" does not mean "not
  replicated".
- *Counting cells instead of people fails.* On the same donors, a common test on single
  nuclei raised false alarms more than 90% of the time.
- *"Supported" does not mean "as large as published".* An Alzheimer signature was supported in
  200 people, but at about one eighth of the published size.

**What it cannot do.** It cannot tell whether a difference is caused by the disease, by
drugs or by how the tissue was handled, and it is not a diagnostic tool.

**How to read this report.** Sections 2 to 4 need no statistics beyond a 95% interval. Section 5
gives the error rates. The formulas are in Appendix A, and the defects we found, with their
corrections, in Appendix B.

# Why count people, not cells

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

# A worked example, step by step

**The question.** @Koenig_2022 found genes that change in heart fibroblasts in dilated
cardiomyopathy, a disease that weakens the heart. We kept 714 genes (adjusted p below 0.05
and a change of more than 1 log2 unit). Do they change in the same direction in the
adults studied by @Reichart_2022? These data come from CELLxGENE [@CELLxGENE_2024]: 44
patients, 12 controls, and 687 of the 714 genes, 408 "up" and 279 "down".

**Step 1: add up the cells of each person.** From here on there are 56 people, not
thousands of nuclei.

**Step 2: measure each gene.** Table 1 follows two people, each with a middle score in
their group, and one gene, *EXT1*, the "up" gene with the most reads. The two people have different
numbers of reads, so we use reads per million, on a log2 scale: one unit more means twice as
much.

**Step 3: compare it with similar genes.** We subtract the average of other
genes with similar expression in the same person. If one person has poor data, those
genes shift too, and most of the problem cancels.

**Step 4: give the person one score.** We repeat this for all 687 genes. The score is the
average of the "up" genes minus the average of the "down" genes. A higher score looks more
like the published disease pattern. A negative score is normal: only differences between
people matter.

{{steps}}

**Step 5: compare the groups.** Figure 2 shows all 56 scores. The averages differ by
{{difference}}. After adjusting for age and sex the difference is **1.27**, with a 95%
interval from 0.98 to 1.55. The groups overlap: this is a difference between averages, not
a way to recognise a patient.

{{people}}

**Step 6: read the answer.** The whole interval is above zero, the expected side, so the
signature is **supported**. If the interval had included zero, the answer would have been
"inconclusive"; if it had been entirely below zero, "opposite".

**Step 7: look at the checks.**

- *Random genes.* We repeated the analysis with 2,000 random sets of similar genes. None
  reached the signature (13.8% of random sets would themselves have been "supported",
  reflecting broad transcriptional differences between diseased and control hearts).
- *Cells and reads.* The groups are alike: a median of 653 nuclei in patients and 623 in
  controls.
- *Other choices.* Four variants planned in advance give almost the same result (Figure 3).
  One removes genes that also change in other cell types, which could reach
  fibroblasts through RNA contamination.

{{heart}}

**What we can and cannot say.** The genes published in one study also differ in other
people. This is a demonstration, not a discovery: both studies had already reported
fibroblast changes, so we expected a positive result. Patients had end-stage disease
and treatment, while controls were organ donors, so drugs and tissue handling may
explain part of the difference. There are only 12 controls.

# When the checks matter

In the heart example every check agreed with the answer. That is not always so. In type 2 diabetes, a 79-gene beta-cell signature
[@Elgamal_2023], with 78 genes available, was supported in 17 patients and 17
controls from @Bandesh_2026: 1.32 (0.90 to 1.74). But 11% of random sets would also
have been "supported", and patients had about half as many cells (median 1,311
against 2,566). After adjusting for cell number the estimate was 1.16 (0.65 to 1.67).
No random set reached the signature. Unlike the heart example, this one cannot be
rebuilt from public files alone, because the rights to one input are under review.

# How often is it wrong?

**How we measured it.** We took people of a single kind, for example only heart patients,
and split them at random into "cases" and "controls". Any difference found is then an
error, while the real variation between donors is kept. We repeated each scenario 2,000 times
with the same functions that users run. To create a true difference, we removed
reads at random from the "up" genes of controls and the "down" genes of cases.

We did this in heart fibroblasts from 44 patients, and in blood monocytes from 92 healthy
adults [@Gong_2025] and 132 women with lupus [@Perez_2022]. The method had been tuned on
the heart data. The blood data had never been used in the project, and the limits for
passing were fixed in the repository before running.

{{errors}}

**False alarms are close to the expected 5%** (Table 2). Over 17 scenarios in each group of
donors, the total was 2.8% to 5.2% in the heart and 2.8% to 6.0% in blood. Of the 102 separate "higher" and "lower"
rates, three were above 2.5% by more than simulation error: 3.3% in the heart, with 50
against 400 nuclei, and 3.3% and 3.2% in lupus. The method passed the limits in both tissues.

{{power}}

**Small studies miss a lot, and how much depends on the donors** (Figure 4). With six
people per group, the same change was found 63% of the time in the heart, 82% in healthy
blood and 34% in lupus, where patients differ much more in these genes. Adjusting for age
and sex with so few donors costs more: 44% in the heart. No single minimum number of donors
fits every study.

**Signatures that replicate only in part are harder to confirm.** The figures above change
every gene equally. In a later test, with rules fixed in the repository before running, we changed only some genes,
by different amounts. With the same average change, results were close to those above, even
when a quarter of the genes went the other way. When a quarter of the genes carried all of the
change, 7 points fewer differences were found on average, so our figures are optimistic for
such signatures. When only half of the genes replicated, 6 people per group found it 21% of the
time in the heart, 35% in healthy blood and 11% in lupus; 20 per group, 59%, 81% and 33%.
When as many genes went one way as the other, the first run wrongly said "opposite" too often
(up to 3.8%, expected 2.5%). The simulation did not balance the two directions exactly. A
second run that did, planned after seeing the first, met the limits (at most 3.4%).

**The random-gene check does not reduce false alarms.** Without a true difference,
almost every result that was wrongly "supported" in version 0.7 also passed it. It answers a
different question: whether these genes stand out from others.

# Compared with existing methods

We ran other methods on the same kind of random splits, under a protocol fixed in the
repository before running, and without adjusting for age and sex. Five methods ask whether
the groups differ: Replicell (version 0.9); an ordinary *t* test on its score; scanpy's
per-nucleus gene score, which follows Tirosh et al. [-@Tirosh_2016], tested across nuclei
or averaged per donor; and `fry` from limma [@Ritchie_2015]. Three ask whether these genes
stand out from others: the random-gene check and two settings of `camera` [@Wu_2012].

{{methods}}

**Testing nuclei as if they were people fails** (Table 3). It raised false alarms in more
than 90% of comparisons, and once all methods were set to the same false-alarm rate it
was also the worst at finding true differences. `camera` with its default setting had a
similar problem, because the default assumes that genes in a set vary almost
independently. Estimating the correlation from the data largely solved it, though it still
had a small excess at four donors per group (6.8%).

**Replicell v0.9 kept false alarms near 5% across all five null scenarios** (4.6% to 5.5%)
and found more true differences than `fry` (53% against 47%) and than averaged nucleus
scores (43%). In this balanced, unadjusted design, HC2 with Satterthwaite degrees of
freedom reduces algebraically to the ordinary two-sample *t* test on the same score, so
both gave identical results (53.1% found; label: equivalent). Their difference appears
only when groups have unequal sizes, unequal variances or covariates (Appendix B). With
50 against 200 nuclei, total false alarms were 5.5%, with a small residual lean towards
the group with fewer nuclei (3.6% lower against 1.9% higher; down from 4.5% in version 0.8).

An earlier run of this same comparison on version 0.8 had exposed two weaknesses—HC3
intervals were too cautious (49% found) and uneven nuclei leaned more strongly to one
side—which motivated version 0.9 (Appendix B).

The comparison has limits of its own. Every gene changed by the same amount, which suits
methods that average genes. limma's usual filter kept fewer than half of the signature
genes. And we wrote both the software and the comparison.

# A contested signature

A useful tool must also be able to say no. @Mathys_2019 listed genes changed in Alzheimer's
disease in six brain cell types. @Murphy_2023 argued that most were false discoveries,
because cells had been counted instead of people. We tested the lists in 100 patients and
100 controls from another brain bank [@Lee_2026], drawn at random. Excitatory neurons
were the main analysis. The rules asked for at least half of the published change.

{{alzheimer}}

**The answer was mixed.** The main list went in the published direction, but the
difference was about one eighth of the expected one (Table 4). It is also fragile:
adjusted for sequencing depth, its interval just reaches zero. The lists for microglia
and oligodendrocyte precursors did not replicate. Note also that the inhibitory-neuron
list contains only two "up" genes (and 50 "down"), making its score sensitive to those
two genes, and that "Expected" (raw published log2 fold changes) is not on the exact same
scale as Replicell's score, which shrinks changes in weakly expressed genes via a prior
count of 2 and subtracts expression-matched background genes.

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
- **Equal groups by construction.** The simulations add effects by binomial thinning of
  reads without inter-gene co-expression, and do not include bias from drugs,
  tissue handling, batch effects or cell labelling. Real case-control studies often have
  them, and the software cannot detect them.
- **No clear failure.** We do not yet have an example in which a main signature clearly
  fails. In the Alzheimer study only secondary lists did.
- **Paired evidence comes from one cohort.** Tested on 89 real longitudinal pairs of
  healthy blood monocytes (seven days apart; @Gong_2025), the single-draw read thinning
  from version 0.8 failed our seed-stability rule under uneven cell counts (50 against 200:
  9% of null verdicts flipped across random seeds). Switching paired mode to the same
  deterministic background-adjusted score (`wb_score`) in a follow-up protocol on the same
  89 pairs removed seed noise completely and kept false alarms between 4.1% and 5.4% (zero
  one-sided excesses), with no loss of detection. Because this was a second-stage test on
  one blood cohort, paired mode has not yet been benchmarked on a second paired tissue.
  Paired estimates are also smaller when samples are shallow, so they should not be compared
  with estimates from different people.
- **Two-sided signatures only.** Both "up" and "down" genes are required; one-sided gene
  sets (such as positive marker modules) are not supported.
- **Multi-cohort synthesis is not evaluated here.** Appendix A summarises the random-effects
  model for three or more cohorts, but this report does not benchmark it under true
  between-study heterogeneity.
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

```{=latex}
\appendix
```

# Method in detail

**Input.** Raw counts for one cell type, a table of donors and a signature whose
genes are marked up or down. The software checks the inputs and shows a summary with
a hash. The analysis runs only if the inputs still match that hash.

**Score.** Counts are summed per donor, normalised with TMM [@Robinson_2010] in edgeR
[@Robinson_2009], and converted to log2 counts per million, $y_{gi}$ for gene $g$ and
donor $i$, with a prior count of 2. With $U$ up genes and $D$ down genes, the score is

$$s_i = \frac{1}{|U|}\sum_{g \in U} y_{gi} - \frac{1}{|D|}\sum_{g \in D} y_{gi}.$$

Each $y_{gi}$ is taken relative to the mean, in the same donor, of
the other genes with similar average expression (up to 20 groups of genes). A shift
that affects all such genes, for example because a donor has few cells, cancels. Because
the prior count of 2 compresses log fold changes of weakly expressed genes and the
background mean is subtracted, the score is a relative, attenuated contrast rather than an
unadjusted average log2 fold change.

**Verdict.** For different people, a linear model compares the scores of cases and
controls, with up to five covariates. The 95% interval uses HC2 standard errors
[@Long_2000; @Zeileis_2020] and a *t* distribution with Satterthwaite degrees of freedom
[@Bell_2002; @Pustejovsky_2018], which stay reliable when groups are small, unequal or differently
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

# Defects found, and their correction

The tests above describe version 0.9. Earlier versions did worse, and we report how.

## Uneven numbers of nuclei (corrected in version 0.8)

Our first study, on version 0.7, split the 44 heart patients at random (Table 5). The verdict was too cautious. The last row showed a serious problem: with 50 nuclei per donor in one group
and 200 in the other, the random-gene check raised a false alarm in 31% of repeats.

{{calibration}}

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
uneven. The verdict between different people did not change in version 0.8.

{{defect}}

After the correction, no result that the software still shows had a false-alarm rate
above 6.8% (Figure 5). True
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

## A less cautious verdict (version 0.9)

The comparison with other methods had found two weaknesses: the verdict was too
cautious, and with uneven nuclei it leaned towards one side. HC2 intervals with
Satterthwaite degrees of freedom replaced HC3 intervals, which overcorrect in small
samples, and the score became relative to similar genes. We chose both in development on
the same patients, fixed the rules for adoption, and then ran both versions on the same
2,000 new random draws per scenario.

{{verdict}}

**The new version passed.** Averaged over the eight main scenarios, it found 4 points more
true differences (Table 6). False alarms stayed between 2.8% and 5.2%. With 50 against 200
nuclei, false "lower" results were 2.9%, against an expected 2.5%. With 50 against 400 they
fell from 4.5% to 3.3%, which is still a small excess. When adjusting for age and sex with
few donors, the interval remains cautious. Most of the gain comes from using the allowed
false alarms in full, not from a better ranking of results.

# References {-}

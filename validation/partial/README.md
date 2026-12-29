# What if a signature replicates only in part?

Our earlier simulations changed every signature gene by the same amount, in the published
direction. Real signatures are less tidy. Here only some genes change, by different amounts,
and some go the other way. The rules were [published before the run](PROTOCOL.md). All numbers
are in [results.json](results.json).

**In short:** the shape of the change matters little unless a few genes carry most of it. If
only half of the genes replicate, a small study will usually miss it.

## Same average change, different shapes

Share of true differences found with 6 / 10 / 20 people per group. The average change is always
0.5 log2 units per gene.

| Signature | Heart | Healthy blood | Lupus blood |
|---|---:|---:|---:|
| Uniform: all genes, equally | 64 / 88 / 100% | 82 / 97 / 100% | 31 / 56 / 86% |
| Varied: all genes, by different amounts | 63 / 87 / 100% | 85 / 97 / 100% | 33 / 52 / 84% |
| Half-strong: half of the genes, twice as much | 58 / 83 / 99% | 84 / 96 / 100% | 34 / 54 / 86% |
| Quarter-strong: a quarter of the genes, four times as much | 46 / 72 / 97% | 77 / 94 / 100% | 30 / 46 / 79% |
| Some-opposite: three quarters as published, one quarter the other way | 57 / 84 / 100% | 83 / 96 / 100% | 33 / 55 / 87% |

By the rules, three shapes are "similar" to the uniform one (about 1 point less on average) and
one is **found less often**: when a quarter of the genes carry all of the change, 7.2 points fewer
differences are found on average (12.2 in the heart). For such signatures our earlier figures were
optimistic.

## Only some genes replicate

Each replicating gene changes by 0.5 log2 units on average; the others do not change.

| Genes that replicate | Heart | Healthy blood | Lupus blood |
|---|---:|---:|---:|
| 75% of the genes | 39 / 64 / 93% | 65 / 84 / 99% | 23 / 32 / 63% |
| 50% of the genes | 21 / 31 / 59% | 35 / 56 / 81% | 11 / 16 / 33% |
| 25% of the genes | 9 / 12 / 18% | 12 / 17 / 30% | 5 / 7 / 12% |

"Inconclusive" is therefore the usual answer when half of a signature replicates in a small
study. "Supported" does not mean that every gene replicates: with 20 healthy people per group it
came out 30% of the time when only a quarter did.

## No net replication

A quarter of the genes changed as published and a quarter the other way. "Supported" and
"opposite" should each come out about 2.5% of the time.

- **The first run did not meet our limits.** Five of 18 rates were too high, one of them
  serious: "opposite" in 3.8% of repeats (healthy adults, 20 per group).
- **The simulation had a flaw.** A quarter of 130 or 42 genes is not a whole number, so one
  more gene per list went the other way. The true change was slightly negative, not zero.
- **We ran a [follow-up](PROTOCOL-2.md) in which the two directions cancel exactly.** It met the
  limits: no serious problem and two rates slightly high (3.4% at most), the maximum allowed
  ([results-2.json](results-2.json)). It was planned after seeing the first result.
- **Random-gene check:** within its limits. When half of all other genes also changed, it
  almost never passed (at most 1.1% of the time in either direction): it is then strict.

## Limits

- Changes are simulated on real people from two tissues. How real signatures are shaped is
  not known; these are plausible cases, not measured ones.
- No covariates and no uneven cell numbers here.
- Genes that change are chosen at random. In real diseases they change in groups.

## Run it again

The data folders are those of the [heart](../verdict/README.md) and [blood](../blood/README.md)
studies.

```bash
Rscript --vanilla validation/partial/simulate.R HEART examples/heart-dcm/signature.tsv 50261229 OUT/heart.tsv
Rscript --vanilla validation/partial/simulate.R HEALTHY validation/blood/signature.tsv 60261229 OUT/healthy.tsv
Rscript --vanilla validation/partial/simulate.R LUPUS validation/blood/signature.tsv 70261229 OUT/lupus.tsv
python validation/partial/summarize.py OUT
```

For the follow-up set `BALANCED=1`, use the seeds in its protocol and add `--balanced` to the last
command. The first run takes about two hours on 12 cores, the follow-up about 40 minutes.

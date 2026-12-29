# Signatures that replicate only in part: protocol

Written and committed before the run.

## Why

In our earlier simulations every signature gene changed by the same amount, in the
published direction. Real signatures are not like that: some genes change a lot, some not at
all, some the other way. The share of true differences that we report could therefore be too
optimistic. This study measures it. It does not change the software.

**A correction first.** Earlier texts said that each gene changed by "1.0 log2 units". The
simulations were right, the words were not: 1.0 was the difference between "up" and "down"
genes, so each gene changed by 0.5. Below we always give the change **per gene**.

## Method

People of one kind are split at random into two equal groups, as before, and changes are
added by removing reads at random. Three sets of people: 44 heart patients, 92 healthy
adults and 132 women with lupus, with the same counts and signatures as in the
[heart](../verdict/README.md) and [blood](../blood/README.md) studies. Version 0.9.0, no
covariates, all cells, 6, 10 and 20 people per group. In every repeat we draw
which genes change and by how much (gamma distribution with shape 2, so most changes
are small and a few large).

| Signature | Genes changing as published | The other way | Mean change of those genes (log2) |
|---|---|---|---|
| **Same average change** | | | |
| uniform (as before) | 100% | 0 | 0.5, all equal |
| varied | 100% | 0 | 0.5 |
| half-strong | 50% | 0 | 1.0 |
| quarter-strong | 25% | 0 | 2.0 |
| some-opposite | 75% | 25% | 1.0 |
| **Partial replication** | | | |
| replicates-75 / 50 / 25 | 75 / 50 / 25% | 0 | 0.5 |
| **No net replication** | | | |
| mixed | 25% | 25% | 0.5 |
| mixed-background | 25% | 25% | 0.5, and half of all other genes change too, at random |

1,000 repeats per scenario, 2,000 without net replication. Seeds: 50261229 (heart),
60261229 (healthy), 70261229 (lupus).

## Readings, fixed now

1. **Does the shape matter?** For each shape with the same average change, we take the share
   found minus that of "uniform", averaged over the three sizes and the three sets of
   people. Below −5 points: found less often, and the README and the report must say that
   our earlier figures were optimistic. Above +5: found more often. Otherwise similar.
2. **Partial replication.** We report how often each is found. No threshold: this is a
   description.
3. **No net replication.** "Supported" and "opposite" should each occur about 2.5% of the
   time, and the random-gene check at 5% in each direction. Problem: the 95% Wilson interval
   lies above that. Serious problem: the rate is also more than 1.5 times that. Acceptable: no
   serious problem and at most 2 problems among 18 rates, for each of the two. The true
   average is zero over repeats, but not exactly in each one, so a small excess is possible.

Everything is published whatever the result. If a reading is bad, the texts will say so, and
any change to the software will be separate work with its own protocol.

**What was seen before this commit:** a technical trial of 12 to 24 repeats per
scenario with another seed, checked for errors, run time and the changes applied. No
share found or false-alarm rate was looked at.

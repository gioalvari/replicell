# Follow-up: directions that cancel exactly

Written after seeing the results of the [first protocol](PROTOCOL.md) and committed before
this second run.

## Why

Without net replication, the verdict failed our limits: 5 of 18 rates were above 2.5%, one of
them serious (3.8% "opposite", healthy adults, 20 per group). See [results.json](results.json).

The simulation has a flaw. In blood, a quarter of 130 and of 42 genes is not a whole number, so
one more gene changed the other way than as published, in each list. The true average
change was −0.016, not zero. The changes were also drawn at random, so in each repeat they did
not cancel exactly. "Opposite" may then be a correct answer to a small true change. This
run tests that explanation. The first result stays published as a failure.

## Test

The six scenarios without net replication, in the same three sets of people, 2,000 repeats
each. One change: in each list, the changes in the other direction are rescaled so that they sum
to exactly the same amount as those in the published direction. Only the verdict is tested;
the random-gene check met its limits. New seeds: 50261230, 60261230, 70261230.

## Reading

Same limits: no serious problem and at most 2 problems among 18 rates. If they are met, the
excess came from the simulation. If not, the verdict has a small real defect when genes
change in both directions, and the README and the report will say so.

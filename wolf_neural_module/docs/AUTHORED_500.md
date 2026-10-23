# Authored-500 engineering collection

This collection implements the authored supplement in [CA-1.1](CORPUS_ACQUISITION_PLAN.md).
It contains **50 individually assistant-authored input/reference problems** and
**450 explicitly scripted construction variants**. It is not 500 independently
hand-written problems, a frozen benchmark, or an admitted training corpus.

The current collection is `local/authored-500-candidate-v4`, using
`authored-staging/4`. The first-50 review set is `local/authored-review-50-v4`.
Earlier local revisions remain historical diagnostics with their source snapshots.
Use [the checkpoint report](../reports/authored_500.json) for hashes and counts.

## Actual mix

| Primary seed mechanism | Examples |
|---|---:|
| Cancellation | 80 |
| Denominator and subset choices | 80 |
| Numerator/denominator representations | 70 |
| Variable/coefficient collection | 60 |
| Partial fractions | 60 |
| Calculation intermediates | 60 |
| Search and goal tradeoffs | 50 |
| Controls | 40 |

| Input size | Examples |
|---|---:|
| Under 100 leaves, separate controls | 100 |
| 100–299 leaves | 150 |
| 300–999 leaves | 150 |
| 1,000–10,000 leaves | 100 |

There are **500 distinct input structures**, **484 exact rational/renaming keys**,
and **50 normalized identity controls**. References have fewer leaves in 344
cases; an equivalent reference is not necessarily a better endpoint for every
goal, or a globally minimal answer. The table names each seed's primary
mechanism; all eight larger variants share the disclosed derivative construction
below. These category counts do not establish eight independently sampled
real-workload distributions.

## How the variants are made

For each literal seed `e`, variant 0 retains the original expression, and
variant 1 constructs `(x+2*y)*e+(y-z)/(x+z+3)`. These form the 100 small controls.
Variants 2–9 build a product-and-quotient source of the form

```text
(e+y+1) * product(x+(i+1)*y+c_i*z+(i+1), i=0..width-1)
    / (x+y+z+2)
```

They then take a first, second, or mixed derivative. The small band uses first
derivatives in x, y and z; the medium band uses x, xx and xy; the large band uses
xx and xy. Product width is the first bounded construction width whose actual
derivative reaches its declared leaf band. For z derivatives, `c_i=i+2` breaks
an x/z symmetry; otherwise `c_i=1`. The retained source, derivative variables,
width and reference source make every construction inspectable and reproducible.
This is generated computation swell, with no zero padding or coordinate
substitution. It is also a deliberately narrow augmentation distribution;
broader authored large constructions remain desirable.

## Checks, ownership and boundaries

All 500 input/reference pairs receive exact kernel equality and eight independent
Fraction evaluations on points satisfying the retained domain. Even normalized
identity controls receive independent evaluations. The restricted arithmetic
parser captures divisors before building the expression, preserving exclusions
such as `y-1 != 0` when `(x-x)/(y-1)` normalizes to zero. Inputs/references,
construction sources, conditions, provenance and checks are retained separately.

Workers are isolated, use one FLINT thread, disable core dumps, and have CPU and
wall bounds. Jobs last at most one hour. Each completed case has an atomic
record; an append-only attempt ledger preserves durations, output sizes and
unresolved/quarantine statuses. Resume pins source, Python, kernel and variant
configuration and retries the same unresolved slot. Inconclusive checks remain
unadmitted; mathematical disagreement quarantines and blocks resume.

No online or private research expressions were copied. Cross-corpus comparison
reads stored family keys from the two frozen synthetic collections, checks shard
hashes and calls no solver on their inputs. It finds **zero exact-key overlaps**.
That does not establish independence: declared ancestry and within-set
equivalence join the proposed 50 designs into **12 conservative groups**. Seeds
`d04`, `d05`, `p03`, `i03`, `i04` and `i06` have conservative links to frozen test
lineages. They cannot become training examples under new names.

The subsequent [full garden/partition audit](CORPUS_PARTITIONING.md) scans all
5,111 garden states with zero exact-key matches, then adds cross-registry
ancestry aliases and garden reservations. Its stricter combined grouping has
**nine components**: 60 records reserved by test ancestry, 400 with conflicting
train/validation reservations, and 40 controls without an external reservation.
This supersedes the earlier twelve-component count for partition proposals.

All records therefore retain `split="unassigned"`,
`purpose="authored_engineering_only"` and `training_admitted=false`.
Human seed review and split admission remain open. The garden key scan is
complete; fresh historical-graph certification is not claimed. The
proposed 300/100/100 assignment has not been made, and 30/10/10 independent
families have not been demonstrated. These examples do not replace Phase C's
factory reviews or scale gate. No neural result or production certificate is
claimed.

## Review and reproduction

Start with the [50-seed review sheet](AUTHORED_SEED_REVIEW.md), then inspect the
larger construction records. Human review is recorded as pending; assistant
authoring notes and automated checks are not labelled human approval.

From the parent repository, using the pinned research environment:

```sh
wolf_neural_module/local/venv/bin/wsn authored build wolf_neural_module/local/new-authored-review --seconds 300
wolf_neural_module/local/venv/bin/wsn authored build wolf_neural_module/local/new-authored-500 --variants 10 --seconds 300
wolf_neural_module/local/venv/bin/wsn authored status wolf_neural_module/local/new-authored-500
wolf_neural_module/local/venv/bin/wsn authored audit-overlap wolf_neural_module/local/new-authored-500 \
  --corpus wolf_neural_module/local/benchmark-candidate-v3 wolf_neural_module/local/benchmark-coverage-v2-r2
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/authored_checkpoint.py
```

The checkpoint command expects the recorded v4 directories. It summarizes
engineering evidence and restrictions; it never promotes data or creates a
training split.

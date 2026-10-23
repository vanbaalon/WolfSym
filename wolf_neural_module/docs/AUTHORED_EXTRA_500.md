# Authored-extra 500: a second, structurally diverse authored collection

Status: **checked candidate collection, 23 October 2026.** All 500 records are
`split="unassigned"`, `purpose="authored_extra_engineering_only"` and
`training_admitted=false`. Human review is pending. Nothing here is admitted
data, a frozen benchmark or a training split.

This collection supplements [Authored-500](AUTHORED_500.md) under
[CA-1.1](CORPUS_ACQUISITION_PLAN.md). That collection has 50 literal seeds and
450 variants from one shared derivative-product scheme, in 12 ancestry groups.
This one targets **construction diversity**. It never reuses that
augmentation scheme.

## What was built

| Item | Location |
|---|---|
| Collection (one record per slot, checksummed) | `local/authored-extra-500-v1/slots/` |
| Compressed export and manifest | `local/authored-extra-500-v1/export/authored_extra_500.jsonl.gz`, `manifest.json` |
| Size plan and allocation | `local/authored-extra-500-v1/plan.json` |
| Review sheet (all 500 rows) | [AUTHORED_EXTRA_500_REVIEW.md](AUTHORED_EXTRA_500_REVIEW.md) |
| Audit report | [`reports/authored_extra_500.json`](../reports/authored_extra_500.json) |
| Construction families | `src/wolfsymb_neural/data/authored_extra_families.py` |
| Staging, checking, export, review | `src/wolfsymb_neural/data/authored_extra.py`, `authored_extra_worker.py` |
| Isolation audit, incl. garden index | `src/wolfsymb_neural/data/authored_extra_audit.py` |
| Tests | `tests/test_authored_extra.py` (22 tests) |

No existing generator, dataset, manifest, report or CLI file was modified.

## Account: who authored what

- **55 construction families**, each designed by the assistant for a stated
  mathematical reason. Each family is one independent calculation with its own
  size parameter, for example matrix order, number of points, iteration depth,
  series order or graph.
- **27 individually assistant-authored literal examples** (a written input and
  a written reference). Every family has one literal. Only 27 were selected,
  because many literals are small and the 100-slot control band was needed by
  families whose constructions are all small.
- **473 procedurally instantiated examples.** A family's recipe is evaluated at
  a parameter, then built exactly, with every divisor recorded before
  normalization.
- **Per family: 7–11 records.** Two families fall short of eight: thermodynamic
  identities and Yang–Baxter. Several of their candidates normalize to a
  constant, so too few distinct non-degenerate inputs remain.

Families by ancestry group:

| Ancestry group | Families |
|---|---|
| linear_fractional_iteration | velocity addition, tangent/tanh multiple angles, sequential Bayes updates, cross-ratio invariance |
| rational_map_iteration | Newton/Halley root iteration, elliptic-curve x-doubling, diploid selection recursion |
| laurent_phenomenon | rank-2 cluster mutations, Somos-4/5 recurrences |
| reciprocal_determinants | Cauchy determinants, Wronskians of reciprocals |
| determinant_algorithms | Dodgson condensation, Plücker relations, Pfaffian² = det, Schur's Pfaffian |
| matrix_rational_identities | Sherman–Morrison, Cayley transform, rotation composition (Gibbs vectors), matrix resolvent identity, Cayley–Hamilton/matrix powers |
| graph_polynomials | weighted matrix-tree theorem |
| elimination_theory | Sylvester resultants, discriminants |
| symmetric_functions | reciprocal elementary symmetric quotients, Schur bialternants |
| hypergeometric_summation | Chu–Vandermonde, Pfaff–Saalschütz |
| q_series | q-binomial theorem and Gaussian polynomials, q-Vandermonde |
| birth_death_queues | M/M/1/K moments, Erlang-B recursion |
| incidence_geometry | Pappus/Desargues collinearity, Ceva/Menelaus/Routh/Van Aubel |
| distance_geometry | Cayley–Menger determinants, triangle and tetrahedron centres |
| rational_parametrizations | half-angle addition, stereographic maps |
| quadratic_form_identities | Cayley–Dickson norm composition, Lagrange/Binet–Cauchy |
| differential_invariants | implicit second/third derivatives, Schwarzian invariance, Poisson-bracket identities, logarithmic-derivative Riccati |
| one family per group | Yablonskii–Vorob'ev polynomials; Jacobi-coordinate kinetic energy; equation-of-state identities; Ising transfer matrices; eikonal/shuffle identities; Parke–Taylor U(1)/Kleiss–Kuijf; Chebyshev/Dickson composition; integer-pole partial fractions; rational de Casteljau; Bézier degree elevation; enzyme rate laws; bilinear transform; rational Yang–Baxter |

**Families deliberately not built.** These would reproduce frozen lineages:

- continuants and continued fractions;
- Lagrange, Neville and barycentric interpolation;
- divided and finite differences;
- telescoping sums;
- Schur-complement and tridiagonal elimination;
- three-term orthogonal recurrences;
- gambler's-ruin chains.

## Measured contents

| Input size | Target | Records |
|---|---:|---:|
| Under 100 leaves (controls) | 100 | 100 |
| 100–299 | 150 | 150 |
| 300–999 | 150 | 150 |
| 1,000–10,000 | 100 | 100 |

- **Size targets:** met by construction parameters alone, with no padding,
  renaming or added cancelling terms. Seventeen candidates over 10,000 leaves
  were excluded as stress cases.
- **Inputs:** 500 distinct input structures. Up to 32 symbols and up to 9,720
  leaves.
- **Reference size:** the reference is smaller than the input in 412 records.
  It is deliberately larger in others: expanded required forms, partial
  fractions, closed forms of nine-term velocity addition.
- **Goal forms differ:** in 178 records, the smallest known representation
  differs from the canonical factored quotient. That is the minimum-LeafCount
  versus required-form split the prompt asked for.
- **Reference sources:**
  - 378 hand-derived closed forms;
  - 27 written by the assistant;
  - 46 from independent enumeration or expansion (spanning trees,
    semistandard tableaux, Leibniz expansion, Gibbs-vector composition,
    explicit Chebyshev/Dickson coefficients);
  - 7 composed closed forms (elliptic doubling);
  - 7 Yablonskii–Vorob'ev polynomials from the kernel recurrence;
  - 35 from the kernel's cancel normal form (Laurent, selection and
    third-derivative cases).

  Kernel-derived references still receive the independent check.
- **Degenerate inputs:**
  - 12 records are **normalized identities**: core normalization already made
    the input equal to its reference. Eight are Riccati log-derivative cases.
    They are flagged per record and act as controls, not hard inputs.
  - 10 further candidates that normalized to ≤ 2 leaves were excluded before
    allocation and are listed in the plan.

## Verification

Every record passed all three checks, and each status is stored separately:

1. **Exact kernel equality** (`equivalent`): 500/500 passed.
2. **The module's own sampler:** passed, or `identity` for normalized
   identities.
3. **An independent check:** eight exact `Fraction` evaluations at points where
   every divisor captured before normalization is nonzero: 500/500 passed. This
   check runs for identity controls too.

Outcomes:
- 0 quarantined families;
- 0 unresolved slots;
- 0 disagreements.

**Domain conditions** are recorded from the construction's actual divisors,
before L0 runs, separately for the input and the reference.

**Quarantine rule.** The kernel sometimes returns `Unknown` even for unequal
inputs; for example, `equivalent(x+1, x+2)` gives `Unknown` with no witness.
So any slot the kernel does not prove equal also gets the independent check. An
exact disagreement at a defined point quarantines the family and blocks export.
This is tested. The kernel behaviour itself should go to the kernel maintainer.

**Jobs:**
- sizing plan: 997 candidates in 14 s;
- check build: 500 slots in 34 s;
- 8 isolated workers, one FLINT thread each, CPU-limited, no core dumps.

Each slot is written atomically when it completes, and a checkpoint is written
after every completion. Resume pins source, kernel and Python hashes. A changed
environment, a corrupted record or a relabelled record stops the build.

## Isolation and overlap (keys only; no solver ran on frozen inputs)

| Compared against | Structural | Exact equivalence | Renaming |
|---|---:|---:|---:|
| benchmark-candidate-v3 (2,500 rows) | 0 | — | 0 |
| benchmark-coverage-v2-r2 (2,500 rows) | 0 | — | 0 |
| garden-engineering-v0 / v1 seed families | — | 0 / 0 | — |
| garden-overlap-index-v1 (5,111 stored states) | 0 | 0 | 0 |
| authored-500-candidate-v4 | 0 | 69 | 69 |

**Equivalence keys behave differently for constant endpoints.**

- **The 69 authored-500 "overlaps":** all 69 are hidden-zero identities. They
  share the trivial equivalence class {0} with authored-500's zero controls,
  and are not shared constructions.
- **Within the collection:** there are 390 exact-equivalence keys and 31
  collision groups. The largest groups are the zero class (69 records from 12
  families) and the constant-1 class. The rest are equivalent parameter
  variants inside one family, for example cross ratios through 1–4 composed
  maps.
- **Open policy decision:** applying the current "equivalence family = split
  group" rule would merge all constant-valued identities across unrelated
  constructions into one group. Grouping constant endpoints by construction
  ancestry instead needs to be decided before admitting any split.

**Renaming keys are limited.**
- Computed for 299 records.
- Unsupported for 198, whose canonical form has more than four symbols.
- Unresolved for 3, which exceeded the fingerprint's node bound.

Frozen keys cover at most four symbols, so the 198 cannot share a renaming key
with them. Zero key overlap does **not** establish independence.

**Ancestry.**
- 55 families fall into 28 ancestry groups and 26 conservative components.
- Declared "same mechanism / special case / generalization" links connect three
  components to existing lineages:
  - Vandermonde and rank-one determinants (validation);
  - reciprocal and resolvent identities and propagator channels (train);
  - authored seed p01.
- **No component links to a frozen test lineage.**
- 25 weaker shared-theme links are listed in the audit but not merged.

## Unmet targets and open items

- **Families below eight records:** two families have seven records.
- **Literal coverage:** 27 of 55 family literals were selected.
- **Weak family:** the log-derivative Riccati family is mostly normalized
  identities.
- **Pending decisions:**
  - human review of the 55 families and the review sheet;
  - the constant-endpoint grouping policy;
  - renaming-equivalence coverage beyond four symbols.

  Any 300/100/100 partition depends on these.

## Reproduce

From `wolf_neural_module/`:

```sh
local/venv/bin/python -m wolfsymb_neural.data.authored_extra plan  local/authored-extra-500-v1 --workers 8 --seconds 3600
local/venv/bin/python -m wolfsymb_neural.data.authored_extra build local/authored-extra-500-v1 --workers 8 --seconds 3600
local/venv/bin/python -m wolfsymb_neural.data.authored_extra export local/authored-extra-500-v1
local/venv/bin/python -m wolfsymb_neural.data.authored_extra review local/authored-extra-500-v1 docs/AUTHORED_EXTRA_500_REVIEW.md
local/venv/bin/python -m wolfsymb_neural.data.authored_extra_audit local/authored-extra-500-v1 --output reports/authored_extra_500.json \
  --authored local/authored-500-candidate-v4 --corpus local/benchmark-candidate-v3 local/benchmark-coverage-v2-r2 \
  --garden local/garden-engineering-v0 local/garden-engineering-v1 --garden-index local/garden-overlap-index-v1
local/venv/bin/python -m pytest tests/test_authored_extra.py
```

Plan and build are resumable in the same directory. Each job is capped at one
hour, and checkpoints are written at least every minute while workers are busy.

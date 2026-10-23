# Benchmark coverage revision

The original frozen candidate (`local/benchmark-candidate-v3`, generator v1)
remains intact. Its category gap is addressed by a separately versioned
construction registry, `data/benchmark_v2.py`, and versioned corpus engine,
`data/benchmark_corpus_v2.py`. The engine fork preserves the source hashes needed
to regenerate the original candidate. No frozen v1 test template moves to train.

## Construction ancestry and partitions

| Partition | Propagator | Representation | Hidden cancellation | Natural swell |
|---|---:|---:|---:|---:|
| Train | 5 | 4 | 5 | 4 |
| Validation | 1 | 1 | 2 | 2 |
| Test | 1 | 1 | 2 | 2 |

There are 30 templates, split 18/6/6. Construction ancestry groups share a
partition, including all coefficient choices, variable renamings and sizes.
Related continued-fraction/elimination constructions stay together in test;
related interpolation/divided-difference constructions also stay together there.

| Partition / ancestry | Templates |
|---|---|
| Train / propagator channels | shared_mass, mixed_mass, weighted_numerators, repeated_propagator, coupled_channels |
| Train / expanded rational identities | cross_cancel, disguised_zero, separated_pair_cancel, fraction_product_identity, resolvent_identity |
| Train / rational differentiation | derivative_rational, mixed_derivative, jacobian_entry, hessian_entry |
| Train / nested rational | nested_fraction |
| Train / polynomial products | expanded_product_chain, sparse_horner_blocks, monomial_content_blocks |
| Validation / irreducible spectra | quadratic_spectral_sum |
| Validation / rational coefficient collection | multivariate_collect_blocks |
| Validation / determinant identities | rank_one_determinant, vandermonde_determinant |
| Validation / rational generating series | series_reciprocal_quadratic, series_reciprocal_cubic |
| Test / interpolation and divided differences | finite_difference_resolvent, lagrange_barycentric, newton_interpolation |
| Test / tridiagonal elimination | continued_fraction_coordinates, gaussian_schur_entry, gaussian_ldu_entry |

The retained eleven train templates disclose their v1 polynomial coordinate
scaling. Every held-out template and every natural-swell template uses its own
construction parameters directly. Size targets vary deterministically within
100–299, 300–999 and 1,000–10,000 leaves. Discrete constructions such as small
determinants have fewer eligible sizes; their actual sizes remain recorded.
Size targets are not achieved by adding zero terms or duplicating problems.

## Mathematical sources

Differentiation chooses the numerator product length before differentiating a
rational function. Mixed derivatives, Jacobian entries and Hessian entries
record the original source CBOR and differentiation variables/order.

Validation series inputs are actual coefficients of reciprocal quadratic/cubic
generating functions. Source CBOR, variable and coefficient order are recorded.
They are not small coefficients enlarged by a later coordinate substitution.

Test elimination inputs are scalar components of a tridiagonal solve, constructed
by forward elimination and, for the first component, back substitution. The
matrix diagonal, off-diagonal, right-hand side and dimension are recorded.
Independent continuant/Cramer's-rule formulas supply references. Auxiliary
references retain shared recurrence DAGs: expanding them previously exceeded
the verification node limit even when the original input was eligible.

Validation cancellations use the matrix determinant lemma and the Vandermonde
identity. Test cancellations use barycentric and Newton interpolation.
Finite-difference resolvents have a factorial/product reference. These references
receive exact kernel and independent Fraction checks. A disagreement quarantines
the record and blocks release; it never selects another seed.

## Admission, audit and timing

The construction audit checks three seeds for every template/stratum cell:
270 cases. The full-corpus audit regenerates every selected input and its
reference check, then verifies exhaustive scalar-symbol-renaming equivalence
separation. Removable poles cannot create a new leakage family. The template
assignment is fixed before sampling, and zero cross-partition overlap is required.

Per-task verification has a recorded 30-second ceiling. Job limits remain at
most one hour, with at most eight workers and one FLINT thread each. Timing
failures stay unresolved and retry the identical seed. For the coverage-v2-r2
build, two such seeds completed when resumed with one worker. Duplicate
representations follow deterministic, recorded attempts; timeouts do not.

Corpus jobs use a single SQLite writer and durable transactions per admitted
task. Freeze regenerates the entire corpus before creating hashed immutable
shards. Mathematical audit requires the pinned source/Python/kernel; integrity
verification is separate. A short or quarantined corpus cannot be frozen.

```sh
wolf_neural_module/local/venv/bin/wsn bench audit-templates --registry v2 --samples 3 \
  --output wolf_neural_module/reports/coverage_v2_review.json
wolf_neural_module/local/venv/bin/wsn bench build-corpus \
  wolf_neural_module/local/new-coverage --registry v2 --seconds 600
wolf_neural_module/local/venv/bin/wsn bench freeze-corpus \
  wolf_neural_module/local/new-coverage --registry v2 --workers 1 --seconds 900
wolf_neural_module/local/venv/bin/wsn bench verify-corpus \
  wolf_neural_module/local/new-coverage --registry v2
```

The construction audit is evidence of synthetic coverage and mathematical
consistency, not template-generalization or neural benefit. It does not replace
Phase C's separate four-factory/100-example review requirement. Development
baseline tables use train/validation inputs only. Test shards may be read for
integrity/provenance checks, but are not passed to solvers for those tables.
Cold-cache Mathematica observations and the remaining real-input adapters remain
separate open gates; no cold-cache speed or production-certification claim is made.

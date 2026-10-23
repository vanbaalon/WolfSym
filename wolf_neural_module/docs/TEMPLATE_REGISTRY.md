# Scalar benchmark candidate registry

This document describes the original frozen v1 candidate. The separately
versioned [coverage revision](BENCHMARK_COVERAGE_V2.md) addresses the category
gaps below and preserves the original inputs and generator for reproduction.

The historical small-template assignment in `data/templates.py` remains fixed
for old garden provenance. Its partition audit found 16 violations, including
related cancellation constructions split across partitions. It is unsuitable
for template-generalization claims.

`data/benchmark_v1.py` defines a separate candidate registry. Relationships are
declared before parameter sampling, and whole relationship groups share a
partition. Thirty templates retain the required 18/6/6 counts:

| Relationship group | Partition | Templates |
|---|---|---|
| Cancellation identities | Train | cross_cancel, disguised_zero, separated_pair_cancel, determinant_zero, nested_disguised_one, fraction_product_identity, resolvent_identity, reciprocal_relation |
| Propagator channels | Train | shared_mass, mixed_mass, weighted_numerators, repeated_propagator, coupled_channels |
| Derivative entries | Train | derivative_rational, mixed_derivative, jacobian_entry, hessian_entry |
| Nested rational | Train | nested_fraction |
| Polynomial representations | Validation | nested_horner, block_collected, content_monomial, sparse_variable_order, product_sum_switch, series_parameter |
| Telescoping | Test | telescoping_chain, barycentric_sum |
| Finite difference | Test | finite_difference |
| Symmetric channels | Test | symmetric_pair |
| Repeated quadratic | Test | repeated_irreducible |
| Coprime quadratics | Test | coprime_denominator_mix |

This conservative grouping exposes a coverage limitation: held-out partitions
need separately reviewed cancellation and natural-swell constructions. The
candidate registry does **not** pass the complete Phase B gate. Moving related
coefficient rows across partitions to balance category counts is prohibited.

## Frozen candidate inputs

`local/benchmark-candidate-v3` contains 1,500 train, 500 validation and 500 test
inputs. The three size strata contain 840, 840 and 820 tasks respectively:
100–299, 300–999, and 1,000–10,000 leaves. All 2,500 representations are unique;
2,420 exact rational equivalence families remain after grouping within splits.
No equivalence family crosses a partition.

Size scaling substitutes a shared polynomial coordinate map into a seeded
construction. It introduces no zero padding, extra summands or copied research
expressions. It is a disclosed synthetic representation change; it does not
supply independent evidence of natural derivative/series swell. The benchmark
version of `determinant_zero` preserves a factored side, because L0 eliminated
the historical engineering constructor's entire cancellation before search.

Every admitted input regenerated from its descriptor before freezing. The
isolation key canonicalizes the exact rational function under every symbol
permutation (at most four unassumed symbols); removable-pole conditions are
ignored for leakage detection, so they cannot evade grouping. Actual expression
structure retains its domain restrictions. Canonicalization timeouts remain
unresolved and retry the same seed. They never acquire a unique fallback key.

The freeze pins generator/dependency sources, configuration, Python version and
kernel hashes. Immutable gzip shards and the manifest bind the selected test
inputs before model selection. Mathematical re-audit requires that environment;
`verify-corpus` separately checks shard integrity and recorded identities.
Worker-count/resume, corrupted shards, cross-partition assignments and single
writer exclusion have tests. The files and all expression contents stay local.

`reports/benchmark_checkpoint.json` records the freeze and full regeneration;
`reports/template_isolation.json` records the sampled registry comparison.
`reports/stratum_engineering.json` covers twelve development inputs and both
goals under a shared wall allowance. It does not read the frozen test shard,
claim cold-process timing, or establish model generalization.

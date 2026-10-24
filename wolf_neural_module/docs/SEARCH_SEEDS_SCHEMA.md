# Search-seed record schema `search-seed/1`

One JSON object per line in `local/search-seeds-500-v1/export/seeds.jsonl.gz`, sorted by `seed_id`.

Seeds are inputs for automatic search and training-data generation. They are **not** solved problems and carry no reference answer. Every row is `split="unassigned"` and `training_admitted=false`.

The rows are produced by `src/wolfsymb_neural/data/search_seeds.py`. The constructions are in `search_seed_families.py` (`search-seed-families/1`).

## Fields

| Field | Content |
|---|---|
| `schema` | `"search-seed/1"` |
| `id` | SHA-256 of the canonical JSON of the exported row without `id` |
| `record_id` | Checksum of the staged record (`records/<seed_id>.json`) before the diagnostic summary was attached |
| `seed_id` | Stable ID `<family>--<12 hex>`, derived from the family and the constructor key only |
| `purpose`, `split`, `training_admitted` | `"search_seed_engineering_only"`, `"unassigned"`, `false` |
| `family` | Construction family (see `FAMILIES`) |
| `category` | `"construction"`. No inverse-scramble controls are included |
| `ancestry.component` | Declared shared construction mechanism. Families in one component share real construction code or mathematics |
| `ancestry.shared_mechanisms` | Shared helper code that links families across components: `cramer_solve`, `graph_catalogue`, `euclid_remainders`, `half_angle_points` |
| `ancestry.related_existing_lineages` | `[lineage, collection, relation]` triples naming related themes in earlier collections |
| `topic_tags` | Broad topics only. Tags carry no ancestry meaning |
| `constructor` | `module`, `version`, `function`, `key`, `params`, `rng_seed` and `rng`. `rng` is `random.Random(rng_seed)`. Rebuilding is `candidate(family, key)['build']()` |
| `expression_cbor` | Base64 of the kernel's canonical CBOR (`kernel.encode`) for the input as constructed (L0 core normalization only) |
| `digest` | Structural SHA-256 of the CBOR bytes (`kernel.digest`) |
| `domain.field`, `domain.powers` | `"Q"`, `"integer"` |
| `domain.construction_divisors` | Every divisor introduced by the construction, recorded through `Dom` **before** normalization. Each entry has `kind`, `expression`, `expression_cbor` and `digest` |
| `domain.kernel_conditions` | `kernel.conditions(expr)`: the denominators that remain visible in the normalized input |
| `domain.construction_divisors_absent_from_kernel_conditions` | Digests of construction divisors that normalization erased from the visible denominators |
| `size.leaves` | LeafCount (`measures.leaf_count`) |
| `size.dag_nodes`, `size.symbols`, `size.symbol_names` | Distinct hash-consed DAG nodes (`len(kernel.validate)`), and the scalar symbols |
| `size.stratum` | `100_299`, `300_999` or `1000_10000` |
| `encoder` | `eligible` (at most 512 nodes and at most 8 symbols), the bounds, and `within_preferred_symbols` (at most 4 symbols) |
| `value_class` | `nonconstant`, `constant_zero` or `constant_nonzero`, computed from the canonical form. Constant seeds are genuine identities, such as a contiguous relation or a partition of unity, and are kept as zero-recognition seeds |
| `explanation`, `expected_phenomena` | What was computed, and which simplification phenomena are expected. These are expectations, not certified outcomes |
| `keys.canonical_key` | Digest of `kernel.canonical_rational(input)`, with status |
| `keys.renaming_key` | `renaming_fingerprint` (exact up to permutations of symbols), with status. Inputs with more than four symbols are recorded as `unsupported_more_than_four_symbols` |
| `verification` | `regenerated_from_parameters`, `cbor_round_trip`, `structural_identity`, `supported_domain`, `size`, plus `defined_sample`. `defined_sample` evaluates the input exactly at 8 rational points where every construction divisor is nonzero |
| `overlap.<index>` | Per approved index: `structural`, `exact_equivalence`, `renaming`. Values are `true`/`false`, `not_available` or `unsupported`. Frozen corpora add `frozen_validation_or_test` and `solver_called_on_frozen_inputs=false` |
| `diagnostic` | `{"sampled": false}`, or a summary of the bounded B2 diagnostic (see below) |
| `review.human_review` | `"pending"` |

The full diagnostic traces are in `export/diagnostics.jsonl.gz`, with schema `search-seed-diagnostic/1`. Each trace records:
- the native B2 limits, stop reason, budget limit and timeout flag;
- whether the catalogue was enumerated completely, and the number of root actions;
- every replayed step, with its action, endpoint digest and leaves before and after;
- the best-found leaves and its CBOR;
- the category: `one_step`, `observed_multi_step`, `temporary_growth`, `unresolved_no_trace`, `unresolved_no_improvement`, `unresolved_timeout` or `unresolved_error`;
- the checks: Python-executor replay, exact kernel verdict, module sampler, and an independent domain-guarded Fraction evaluation.

"Best found" is never claimed to be optimal.

## Manifest

`export/manifest.json` (`search-seed-manifest/1`) contains:
- the SHA-256 and byte size of each export file;
- the plan checksum and selection digest;
- the pinned identity: source hashes, kernel provenance, Python version, and one FLINT thread per worker;
- `resume_identity`, which is the digest of that identity. Resuming refuses a changed identity.

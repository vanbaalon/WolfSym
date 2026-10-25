# Notebook-inspired multi-step simplification examples (500)

Status: **checked candidate collection, 24 October 2026.**

Later derived use is recorded in [engineering admission](../reports/multistep_training_admission.json).
The [round-nineteen cross-registry audit](../reports/round19_barrier_sources.json)
excludes this source from its frozen fit: the connected 436-record TRAIN component
shares Cramer-solve ancestry with reserved global validation; the other 64 records
retain their prior validation role. The original export and flags below remain
unchanged.

- Every record is `split="unassigned"` and `training_admitted=false`.
- Human review is pending.
- Admission to training is a separate decision (§6).

## 1. What this is

There are 500 exact rational-function simplification problems over ℚ. Each one comes with a **replayable multi-step strategy**: a sequence of v2 catalogue actions (`apart`, `collect`, `factor`, `merge_terms`, `factor_content`, `num`/`den`, `cancel`, `expand`) that leads to a much smaller equivalent form.

Every example passes a filter: the strategy must use **at least two steps** and be **strictly smaller** than both:
- every one-shot operation on the whole expression (`cancel`, `together`, `factor`, `expand`, `factor_content`, `factor∘cancel`);
- every single catalogue action applied anywhere in the expression. All enumerated actions are tried; there is no time cap.

| Location (relative to `wolf_neural_module/`) | Content |
|---|---|
| `local/authored-multistep-500-v3/export/authored_multistep_500.jsonl.gz` | The 500 records (manifest beside it) |
| `local/authored-multistep-500-v3/slots/` | One checksummed record per example |
| [AUTHORED_MULTISTEP_500_REVIEW.md](AUTHORED_MULTISTEP_500_REVIEW.md) | Review sheet: leaf path, steps, operations, baselines and input, for every example |
| [`reports/authored_multistep_500.json`](../reports/authored_multistep_500.json) | Audit report |
| `local/arxiv-motif-extraction-v1/` | Held notebook extraction and motif catalogue (178 motifs) |
| `benchmarks/arxiv_held_extraction.wb` | Wolfbook notebook used for the held extraction |
| `src/wolfsymb_neural/data/multistep_families.py`, `multistep_strategy.py`, `authored_multistep.py`, `authored_multistep_audit.py` | Constructions, strategy engine and teacher, staging, audit |
| `tests/test_authored_multistep.py` | Tests (7) |

Each record contains:
- the input and reference (CBOR);
- domain conditions recorded before normalization, plus the action conditions;
- the full trace: each action, the endpoint digest after each step, and the leaf count before and after;
- the size of the best one-shot operation and of the best single action;
- the source of the strategy;
- the inspiring arXiv paper, notebook and motif;
- three separate check statuses.

## 2. How it was made

1. **Held extraction, nothing evaluated.** Wolfbook read each of the 100 archived arXiv hep-th notebooks as text and parsed it into `HoldComplete`. The input cells were turned into held expressions with `MakeExpression`, after stripping comment and empty boxes. Result: 7,554 statements, 4,775 converted exactly and 2,631 approximately. No notebook cell, output or `CompressedData` was evaluated.
2. **Motif catalogue.** Four readers working in parallel described 178 multi-step simplification motifs from 77 notebooks. They recorded only structure (operations, object shapes, strategies) and copied no expressions.
3. **Original constructions.** I designed 36 families in total. Each one performs the *kind* of calculation the motifs show, with my own parameters, and keeps its raw output as the input. Examples:
   - a reduction solve over a common denominator;
   - an adjugate inverse of a Kac–Gram matrix;
   - the ε-coefficient of a Pochhammer ratio;
   - region sums with cancelling 1/ε poles;
   - Brion cone sums;
   - a rationalising half-angle substitution;
   - a Zamolodchikov-type pole sum.

   Ten families were rejected because a single global operation already reaches the best form. They are listed in `REJECTED_SINGLE_STEP`.
4. **Teacher strategies.** The module's native best-first (B2) and MCTS (B3) searches look for the trace over the same v2 actions. The search is limited by states (400) and actions, not by wall time, so it is deterministic. Every native trace is **re-executed by the Python executor**, which checks each step exactly at the changed subtree. The construction is authored; the step sequence is search-discovered.
5. **Selection.** 686 candidates gave 552 non-trivial ones. 134 were rejected for using fewer than two steps; every candidate with two or more steps also beat both baselines. 12 exact duplicates were removed. Then a deterministic round-robin over the 30 productive families picked 500, at most 26 per family.
6. **Verification build.** Each record's trace is replayed from the reconstructed input. The input and endpoint must be exactly equal according to the kernel, and must also agree in 8 independent exact evaluations at points where every recorded divisor is nonzero. **500/500 passed**: no quarantine, no unresolved slots.

## 3. Measured contents

| Property | Value |
|---|---|
| Records / families / groups | 500 / 30 / 10 groups |
| Strategy length | 2: 132; 3: 75; 4: 72; 5: 35; 6: 46; 7: 36; 8: 29; 9: 22; 10: 14; 11: 22; 12: 17 (median 4) |
| Traces with temporary growth (uphill step) | 143 |
| Input size, leaves (min / median / max) | 23 / 117 / 12,915 |
| Size bands | <100: 197; 100–299: 187; 300–999: 57; ≥1000: 59 |
| Margin over the best single action, leaves | at least 1, median 8 |
| Strategy source | native B2: 439; native B3: 61 |
| Actions used | factor 622, apart 561, collect 469, merge_terms 405, factor_content 237, num 60, den 53, expand 48, cancel 41 |
| Inspiration | 80 motifs from 38 papers |

Per family:

| Family | n | Family | n | Family | n |
|---|---:|---|---:|---|---:|
| basis_mixed_forms | 24 | gram_inverse_contraction | 23 | pole_recursion_block | 23 |
| channel_partial_fractions | 24 | hilbert_fractions | 13 | propagator_numerator_reduction | 8 |
| eps_orders_mixed | 23 | ibp_solve_master | 20 | quadratic_pole_residues | 23 |
| marker_fields | 23 | jacobian_parametrisation | 19 | rationalising_substitution | 23 |
| graded_scaling_split | 21 | leading_cancellation | 10 | region_sum | 23 |
| nested_content_collect | 11 | log_derivative | 8 | spurious_pole_pairs | 23 |
| pole_bucket_merge | 22 | pochhammer_eps | 21 | virasoro_gram_inverse | 22 |
| brion_cones | 13 | relative_correction | 6 | weyl_character_b2 | 13 |
| conformal_prefactor | 13 | degenerate_limit | 6 | crossing_orbit | 19 |
| cramer_projection | 8 | discriminant_collapse | 5 | cross_ratio_reparametrised | 10 |

## 4. Isolation (keys only; no solver ran on frozen inputs)

| Compared against | Structural | Exact equivalence | Renaming |
|---|---:|---:|---:|
| authored-500-candidate-v4 | 0 | 0 | 0 |
| authored-extra-500-v1 | 0 | 0 | 0 |
| benchmark-candidate-v3 | 0 | — | 0 |
| benchmark-coverage-v2-r2 | 0 | — | 0 |
| garden-overlap-index-v1 (5,111 states) | 0 | 0 | 0 |

- **Within the collection:** 500 distinct inputs, and one pair of records that are exactly equivalent.
- **Renaming keys:** computed for 444 records; the other 56 have more than four symbols, which the current fingerprint does not support.

## 5. Limitations

- **Two-step examples.** 132 records have exactly two steps. They still beat every one-shot operation and every single action.
- **References are not optimal.** A reference is the best endpoint the bounded teacher found, not a global minimum.
- **Teacher traces are not minimal.** Some 10–12-step traces contain local back-and-forth (`factor` then `apart`). They are valid but not minimal routes; shortening them would be a follow-up.
- **Some families are small.** Ten families contribute fewer than ten examples (5–8), because their constructions often collapse to a single step.
- **Scope is ℚ only.** Transcendental notebook content (logs, polylogarithms, Γ functions, square roots) appears only through rational skeletons such as Pochhammer ratios, rationalised parametrisations and pole structures.

## 6. Provenance and admission

- The notebook archive is evaluation-only, and the attachment licences have not been reviewed. Nothing from the notebooks was copied: only structural motifs, recorded per example as arXiv ID, notebook and motif name.
- All inputs are my own constructions.
- The training sprint excludes "notebook expressions". These records are not notebook expressions, but whether notebook-inspired constructions may enter training is still **your decision**, alongside human review and the cross-registry reservation.

## 7. Reproduce

From `wolf_neural_module/`:

```sh
local/venv/bin/python -m wolfsymb_neural.data.authored_multistep plan   local/authored-multistep-500-v3 --workers 8 --seconds 3600
local/venv/bin/python -m wolfsymb_neural.data.authored_multistep build  local/authored-multistep-500-v3 --workers 8 --seconds 3600
local/venv/bin/python -m wolfsymb_neural.data.authored_multistep export local/authored-multistep-500-v3
local/venv/bin/python -m wolfsymb_neural.data.authored_multistep review local/authored-multistep-500-v3 docs/AUTHORED_MULTISTEP_500_REVIEW.md
local/venv/bin/python -m wolfsymb_neural.data.authored_multistep_audit local/authored-multistep-500-v3 --output reports/authored_multistep_500.json \
  --authored local/authored-500-candidate-v4 local/authored-extra-500-v1 --corpus local/benchmark-candidate-v3 local/benchmark-coverage-v2-r2 \
  --garden-index local/garden-overlap-index-v1
local/venv/bin/python -m pytest tests/test_authored_multistep.py
```

The plan took about 6 minutes and the build about 2 minutes, with 8 workers and one FLINT thread each. Both are resumable, and the directory pins the source, kernel and Python versions.

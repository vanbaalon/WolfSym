---
id: NS-AUDIT-1
title: "Neural simplifier — audit of the first increment, ProofGarden review, next steps"
date: 2026-10-23
status: adopted-roadmap
requires:
  - id: NS-2
  - id: PG-1   # WolfSymb_ProofGarden_Training_Data_Spec_v1.md
---

# Neural simplifier: audit, ProofGarden review and next steps

**Adopted roadmap.** The audit's measurements below describe the earlier
increment. Approved execution decisions are recorded in `ROADMAP_EXECUTION.md`;
current evidence and open gates are in `../reports/STATUS.md`.

## Consolidated position — 26 October 2026

The checked scalar-rational search platform, graph data engine, MLX training
and native small-controller inference are implemented. The latest controller
passes its three-seed fitting/retention tolerance, but the
[round-25 fresh-ranking gate](PERFORMANCE_ROUND_25.md) does not pass.
Complete-solver benefit remains unproved. No model is production-promoted.
The [current assessment](../reports/STATUS.md) separates implemented capability
from experimental benefit. The [active plan](SIMPLIFIER_TRAINING_SPRINT.md)
replaces historical next-step lists with a bounded fitting-only coverage repair,
genuinely fresh confirmation, and an equal-time native B2 comparison only if
ranking succeeds. NS-2 gates
and the original measurements below remain unchanged.

## Historical resolution — 24 October 2026

The verdict and measurements below are retained from the original audit.
They must not be read as the current implementation inventory. See
[current status](../reports/STATUS.md) and the
[verification receipt](../reports/neural_campaign_checkpoint.json).

| Original concern | Current evidence | Remaining work |
|---|---|---|
| No network or training loop | Name-free encoder, NumPy ns-s, MLX AdamW and explicit neural search exist; three 462,517-parameter graph models trained | No demonstrated search advantage: 2 wins / 68 ties / 2 losses; ranking parity fails in 2 of 96 cases |
| First training blocked by review/scale gates | Small engineering pilots have run ahead of full data admission | Reviews, scale, controls and frozen evaluation still gate headline claims and promotion |
| Module untracked | Committed from `e56131e`; subsequent code and receipts through `db86ebd` | Concurrent new files require their own review/commit |
| Duplicated corpus work | 22 superseded local collections archived with compatibility links; older plans and detailed status archived | Versioned corpus builders still duplicate code; archiving is not a consolidation of that code |
| Full-expression proof on every native child | Runtime 0.1.6 checks changed subtrees on admitted transitions; public actions/garden edges remain checked; proposals are cached | Largest propagator case still expands only 1–3 states on the diagnostic; local checking alone did not solve throughput |
| Tiny, effectively greedy gardens | New seeds: 112–919 leaves, median 266; 50 families, 2,960 states, 71,315 replayed edges; 150 teacher traces reaching depth 12 | Only 12/50 families require at least two moves for the best observed endpoint; targeted non-greedy factories remain necessary |
| Two overlapping searches | Parent `SimplifyStrategy` and module search still coexist | Preserve action, replay, domain and budget semantics while converging on the parent hook; see [integration ledger](UPSTREAM_REQUESTS.md#search-convergence-contract) |

Priorities now are search convergence, useful progress on large inputs,
ranking stability and harder multi-step cases. More corpus bookkeeping or
model scaling does not by itself address the failed benefit gate. The
[dated campaign](SIMPLIFIER_TRAINING_SPRINT.md) retains the open acceptance gates.

The [historical next-round experiment plan](archive/SIMPLIFIER_TRAINING_SPRINT_through_round24.md#next-round-learn-useful-decisions-and-control-exploration)
now specifies R0–R5: reproduce the failure diagnostics, demonstrate fitting on
informative decisions, test control of exploration, generate independent
reversible families with horizon labels, and run matched three-seed comparisons.
R0 diagnostics, R1 fitting controls and R2 native scheduling are implemented;
their training-only checks pass. Broader validation and the Mathematica pivot
check now precede further data scaling. See the consolidated
[decision record](../reports/latest/round2.json). No neural search advantage or
promotion has been established; R3–R5 and the independent correctness concerns
remain open.

**Scope.** This document audits what is in `wolf_neural_module` as of 23 October 2026 against NS-2 (`NEURAL_SIMPLIFIER_PLAN_V2.md`). It also reviews the ProofGarden training-data spec (PG-1) and sets the next steps. Numbers marked *measured* come from the module's own reports or from runs made for this audit. Numbers marked *target* are proposals.

## 0. Verdict at the original audit snapshot

- **The engineering foundation is solid and honest.** It has exact actions on the real kernel, replayable traces, two independent checks, recorded domain conditions, a LeafCount validated against Mathematica 15.0.1, a careful Mathematica harness, family-split data with leakage audits, and MLX working on the M5 Max. 67 tests pass in 1.2 s.
- **Nothing neural exists yet**, which is correct for this stage (NS-008 onward is pending).
- **The deterministic search cannot yet beat `FullSimplify`, and the reason is the action space, not the budget.** On the 20-task smoke suite B2 ties on 14 tasks and loses on 6. Every loss needs one move the library does not have: **combining a chosen subset of a sum's terms**. With a 50× larger budget B2 explores everything reachable and still stops at the same result.
- **That missing move is exactly where a neural policy earns its place.** Choosing which terms to merge, collect or partial-fraction is combinatorial (2ⁿ subsets). Finding that choice is the USP's natural first job.
- **Python bookkeeping is about 10× the kernel time.** Re-validating and re-hashing the whole expression for every action dominates. This confirms that the hot loop must be cached now and moved to C++ later.
- **The benchmark is too easy and too narrow** to support any conclusion: 5 templates, ≤ 200 leaves, and `FullSimplify` finishes in 3–75 ms. Train and test share templates.
- **ProofGarden should become the data engine of NS-2**, implemented over NS-2's macro-actions on the real kernel, not as a separate toy-algebra project. Its tensor, Clifford and rule-level parts wait for kernel support.

---

## 1. What was built (verified)

| Ticket | Status reported | Audit finding |
|---|---|---|
| NS-001 package, `wsn system check` | Implemented | Confirmed. One import boundary (`kernel.py`); MLX is optional and imported only by `--mlx`. |
| NS-002 measures | Partial | `leaf_count` matches Mathematica `LeafCount` on 240 fixtures (`reports/leafcount_validation.json`). `mma_default` is not done. |
| NS-003 Mathematica harness | Implemented | Good. It freezes suites, runs `Simplify`/`FullSimplify` over a time grid, checks Mathematica outputs and imports them back for LeafCount. **Issue:** the "warm" mode times Mathematica's cached result (≈ 0.015 ms) and is meaningless for speed. Use cold runs only for timing. |
| NS-004 generators / data | v0 | 2,000 tasks and 1,058 families from **5 templates**: G1 one product of three linear factors; G2 one propagator sum; G3 derivative, Jacobian entry, series coefficient. Splits are by seed hash, so **every test template also appears in train**. Fine for plumbing, not for generalisation claims. |
| NS-005 actions / executor / checker | Partial | Only `factor`, `cancel`, `together`, `expand` on whole subexpressions. Replay, stale-action rejection, mutation tests, kernel `equivalent` plus independent `Fraction` sampling and domain conditions are all done well. |
| NS-006 baselines | Partial | B0/B1/B2 exist. **B3 (MCTS) and B4 (exhaustive) are missing.** The benchmark ran B2 with `max_actions=48`, so it expanded only 1–2 states and stopped on `budget_exhausted`. |
| NS-007 upstream requests | Recorded | `docs/UPSTREAM_REQUESTS.md`. Also notes that `factor` works over ℚ only, not ℚ(i); NS-2 §5 must be corrected. |
| NS-008 state builder / encoder | Pending | — |
| Training data with labels (teacher trajectories, action sets, op timings) | Not started | No state/action records yet; tasks are inputs only. |

**Housekeeping found:**

- The parent `.gitignore` rule `docs/` also matches `wolf_neural_module/docs/`, so **every plan in this module is untracked**. The owner should add `!wolf_neural_module/docs/` or decide otherwise.
- `build/`, `dist/` and `*.egg-info` exist on disk but are correctly ignored by the module's `.gitignore`.

---

## 2. Measured findings

### 2.1 Quality against `FullSimplify` (smoke suite, 20 tasks, cold, 1 s limit)

| Template | Tasks | Result | Note |
|---|---:|---|---|
| G1 product of linear factors (compact or expanded) | 7 | tie (19 leaves) | `factor` at the root solves it; no search needed |
| G3 derivative / Jacobian / series coefficient | 7 | tie | One `cancel` or `factor` |
| G2 propagator sum (two variants) | 6 | **loss** | Inputs of 53–98 leaves. B2 reaches 53–74; `FullSimplify` reaches 51–56 |

Example of a loss (measured):

```text
input / B2:   19/(m²−s) + 6/(m²−t) + 10/((m²−s)(m²−t)) + 18/(18m²+s+3t)          57 leaves
FullSimplify: 19/(m²−s) + 2(5+3m²−3s)/((m²−s)(m²−t)) + 18/(18m²+s+3t)              56 leaves
```

`FullSimplify` merged **two of the four terms** (`6/(m²−t) + 10/((m²−s)(m²−t))`) and factored the numerator's content. The current actions can only `together` a whole sum, which yields 74 leaves.

**Measured:** B2 with a 5 s budget, 2,000 actions and 400 states explores everything reachable and stops at `frontier_exhausted` with 57 leaves. **The gap is in the action space.**

### 2.2 Time

| Template | `FullSimplify` (cold) | B2 | Comment |
|---|---|---|---|
| G1 / G3 | 3–5 ms | 5–12 ms | B2 is slower on trivial inputs |
| G2 | ≈ 75 ms | 7–14 ms | B2 is faster but loses on quality |

**Profile (measured, 400 actions on the G2 example):**

- Kernel operations take about **11 ms**.
- The whole search takes **194 ms**.
- About 70 % of that is `validate()`/`postorder()`: 828 Python re-traversals of the entire expression.
- A further ≈ 11,000 CBOR-serialise-and-SHA-256 calls compute node digests.

Equivalence checking is cheap, because it runs only on new states. **Python bookkeeping costs about 10–15× the algebra.**

### 2.3 What this means for the plan

1. Before any network: add the missing actions, make bookkeeping incremental, and budget by wall time. Otherwise the ablation gate compares a network against a crippled baseline.
2. The **term-subset choice** (which terms to merge, collect or partial-fraction together) is combinatorial. A deterministic heuristic can propose candidates but cannot rank them well. This is where the network should first prove itself.
3. The benchmark must become harder and template-disjoint before targets are ratified (NS-2 §11.3, §11.5).

---

## 3. ProofGarden spec (PG-1) review

PG-1 proposes training data built from **verified equivalence/proof graphs**: puzzle factories, multiple teachers, graph-limited action values, an adversarial curriculum, and an ablation against inverse-scramble data.

### 3.1 Adopt

| PG-1 idea | Why it matters | How it fits NS-2 |
|---|---|---|
| **Store the graph, not a trajectory** (§2.2, §5) | Many good moves per state; labels can be recomputed when the teacher improves | Becomes NS-2's teacher store. Nodes are expression digests plus context; edges are `(node, op, args)` with measured time and output size |
| **Graph-limited Q labels and soft targets** (§2.4) | Multi-positive policy targets, value targets, "unresolved ≠ bad" | Replaces NS-2 §8.2 round-0 labels |
| **Complexity traps** (§3.2) | Exactly the G2 failure: merging terms first *raises* the size, then factoring lowers it | First factory for D1 |
| **Hidden cancellations** (§3.1, in scalar form) | Partial cancellations across distant terms: telescoping, partial-fraction identities, disguised zeros | Second factory |
| **Goal reversal** (§3.3) | Forces genuine goal conditioning | Needs form predicates (expanded, factored, collected in `v`, partial fractions in `v`), added to `Goal` |
| **Strategy competitions** (§3, factory 10) | Greedy / B2 / B4 / MCTS / neural on matched budgets | Same as NS-2 §7.3 baselines |
| **Adversarial curriculum** (§6.3) | Train on the model's own failures that a stronger teacher can solve | Merges with NS-2 expert iteration (M5) |
| **Inverse-scramble control** (§9) | Shows whether graph supervision is worth its cost | Second ablation, next to NS-2's network-versus-B2 ablation |
| **SQLite + content-addressed blobs + JSONL export** (§5.3) | Resumable, re-labelable, auditable | Adopt as is |

### 3.2 Adapt

| PG-1 assumption | Problem | Resolution |
|---|---|---|
| Rule-level actions `(rule, location, substitution, direction)` with certificates | WolfSymb has no rule engine yet (TL-1 is a placeholder). A temporary standalone algebra (PG-1 §10.1) is the toy kernel NS-2 rejected | Edges are **NS-2 macro-actions on the real kernel**. The "certificate" is the exact kernel op plus the module checks. Rule-level edges arrive with D3 relations and TL-1 |
| Clifford as the "preferred first physics benchmark" (Stage II) | The kernel has no noncommutative algebras yet | Scalar rational functions first (D1). Clifford follows when V1 M3 lands |
| Separate `proofgarden` package and CLI | Duplicates `wsn` infrastructure (digests, budgets, checks, manifests) | Subpackage `wolfsymb_neural.garden`, CLI `wsn garden …` |
| Per-edge independent certificate checking | The current `Fraction` check per edge would dominate graph-building cost at 10⁵–10⁶ edges | Exact op plus kernel verdict on every edge; the independent check runs on admitted endpoints and a random 5 % of edges, using modular evaluation instead of `Fraction` |
| PyTorch MPS fallback | Unneeded: the MLX smoke passes on the M5 Max, and the NumPy reference covers CPU | Drop |

### 3.3 Defer

Tensor, Bianchi and Schouten factories; symmetry disguises for indices; near-miss negatives and the validity/abstention head. Macro-actions are exact by construction, so the existing mutation tests cover near-misses for D1. Also deferred: the macro-programme head (NS-2's policy already acts at the macro level).

### 3.4 Document precedence

**NS-2 governs scope and gates. PG-1 specifies the data engine** within that scope. Where they disagree, §3.2 above applies until NS-2 is amended to v2.1 (§5).

---

## 4. Next steps

Phases are ordered by dependency. Each ends on measured evidence. Durations are indicative for one agent.

### Phase A0 — C++ runtime skeleton (≈ 1 week, starts now; design in §8)

| Ticket | Work | Done when |
|---|---|---|
| **NS-C01** Build | `wolf_neural_module/cpp/` defines the static library `wolfsymb_neural_rt`, compiled into `wolfsymb._core` as the submodule `neural` when `WOLFSYMB_WITH_NEURAL=ON` (§8.2). Needs the first parent commit and the two-block parent patch | `wolfsymb._core.neural.version()` is importable; the kernel builds unchanged with the option off |
| **NS-C02** Bridge | `neural/kernel_bridge.hpp` is the only runtime file that includes kernel headers. Live `Expr` objects pass directly (one kernel instance) | `ping(expr) is expr` holds for D1-dev inputs; pointer identity is preserved |
| **NS-C03** Native state store | Per-node memo keyed by the hash-consed node pointer: validation, statistics and digests computed once per node, ever | Profiling shows no repeated whole-expression traversals |
| **NS-C04** Differential harness | Python B2 stays as the reference implementation. With the same configuration and an action budget (not wall time), C++ B2 must produce the **identical trace and result** | Identical traces on the smoke suite and D1-dev |

### Phase A — Make the deterministic scaffold a real baseline (≈ 1–2 weeks, in C++)

| Ticket | Work | Done when |
|---|---|---|
| **NS-010** Action library v1 | **`merge_terms(add_node, subset)`**: `together` on a subset of a sum's terms, then rebuild the sum. Plus `factor_content`, `num(op)`/`den(op)`, `collect(v, coeff_op)` and provisional `apart(v)`. Subset *proposals* are bounded and deterministic: pairs; terms sharing a denominator factor; terms sharing a variable; capped at K per node. Python versions are kept for the differential tests | Every action replays (in Python too) and checks; mutation tests extended |
| **NS-011** Overhead budget | Replaces the earlier Python caching work: measure orchestration against kernel time in C++ | Measured: orchestration ≤ kernel time on the smoke suite (Python today: ≈ 10–15×) |
| **NS-012** Wall-time budgets and anytime traces | B2 budgets set by seconds (matched to the Mathematica time grid), not `max_actions`; record best-so-far over time | Anytime curves in the report |
| **NS-013** B3 and B4 | Uniform-prior MCTS; exhaustive bounded search for small inputs (also the garden builder's core, so Phase C generates data natively) | B4 gives ground truth on ≤ 60-leaf tasks |

**Phase A exit:** on the smoke suite, B2 ties or beats `FullSimplify` on all G2 tasks, or the remaining gaps are explained by named missing actions.

### Phase B — Benchmark D1 v1: harder, diverse, template-disjoint (≈ 1–2 weeks, overlaps A)

| Ticket | Work | Done when |
|---|---|---|
| **NS-014** Template library | At least 30 templates. Propagator sums with numerators, partial-fraction mixtures, rational functions in 3–6 variables, nested products, derivatives and Jacobians of rational functions, multivariate series coefficients, hidden partial cancellations, sums with shared subexpressions. Sizes 10²–10⁴ leaves | Templates documented with provenance |
| **NS-015** Template-level splits | Whole templates and size ranges held out; leakage audit also by template ID | Zero template overlap between train and test |
| **NS-016** D1-dev / D1-test v1 | ≥ 2,000 dev and ≥ 500 test tasks across size strata; Mathematica timed cold over `{0.1, 1, 10, 100, 300}` s | Baseline table B1/B2/B4 vs `Simplify`/`FullSimplify` by stratum |
| **NS-017** Ratify targets | Apply the NS-2 §11.5 pivot rule using measured headroom | NS-2 §11.3 targets confirmed or amended, with date |
| **NS-023** D1-real from existing notebooks | Static extraction of stored outputs, never re-running notebooks (§7) | Inventory, extraction report and the first D1-real test set; statistics feed NS-014 templates |

### Phase C — ProofGarden-scalar data engine (≈ 2–3 weeks)

| Ticket | Work | Done when |
|---|---|---|
| **PG-S1** Garden store | SQLite (nodes, edges, seeds, splits, jobs) + content-addressed CBOR blobs + JSONL/Parquet export + manifest | Resumable; deterministic across worker counts |
| **PG-S2** Graph builder | B4 on small seeds and wide B2 on larger ones, 30–200 states per seed; edges record op time, output size and check status | Every edge exact; independent checks on all admitted endpoints and sampled edges pass |
| **PG-S3** Labels | Graph-limited Q (`cost + λ·work`), soft policy targets with temperature τ, unresolved masks, censored value targets, op-cost targets with censored timeouts | Labels recomputable from the stored graph |
| **PG-S4** Factories | Complexity traps (kept only if greedy fails and the graph succeeds), hidden cancellations, goal reversal (with form predicates), strategy competitions | Each factory has a difficulty parameter and ≥ 100 hand-inspected examples |
| **PG-S5** Inverse-scramble control set | Same seeds, labels from reversed construction paths only | Ready for the data ablation |

**Phase C exit:**

- ≥ 5,000 seed families; 150k–400k states (PG-1's planning range);
- generation throughput measured on the M5 Max;
- zero unchecked edges;
- template-level leakage audit passes.

### Phase D — Network v0 and the two ablations (≈ 3–4 weeks; NS-2 M3–M4)

| Ticket | Work | Done when |
|---|---|---|
| **NS-018** State builder | Graph features, polynomial blocks, variable entities, candidate-node selection, and **term-subset candidates as first-class action arguments** | Golden features stable; renaming-invariance test passes by construction |
| **NS-019** Model `ns-s` | Stage A (cached by node identity) + stage B + policy, value, cost and stop heads. **The NumPy reference is the specification**; only plain ops (linear, layer norm, attention, GELU) | NumPy/MLX parity on golden fixtures |
| **NS-020** Training | MLX behavioural cloning on garden labels; safetensors + manifest; resume | Heads beat trivial predictors on validation |
| **NS-021** Neural best-first | Batched evaluation, priority = predicted gain per predicted second, memo | Network share of wall time measured |
| **NS-022** Ablations | (a) network vs B2 at equal wall time (NS-2 §11.2); (b) garden labels vs inverse-scramble labels at equal capacity (PG-1 §9); three seeds | **USP gate decided**; negative results reported |

### Phase E — C++ network inference (runs alongside Phase D)

The search core is already in C++ from Phase A0 (§8). This phase adds inference to the same runtime.

- Implement plain ops (linear, layer norm, attention, GELU) on Apple Accelerate, a `.safetensors` reader, and the `ns-s` architecture with dimensions taken from the manifest. No ML framework is linked.
- The NumPy reference stays the specification. Every change to the architecture lands in NumPy first, then in C++ with golden parity tests.
- **Exit:** parity with NumPy within the stated tolerance; per-state overhead on small inputs in the tens of microseconds (*target*, to be measured); the small-input stratum no more than 2× slower than `Simplify`.

### Phase F — Expert iteration, adversarial curriculum, headline (NS-2 M5)

- Neural MCTS self-play generates new garden graphs (the adversarial factory, PG-1 §6.3).
- Retrain; promote a model only on validation.
- Frozen D1-test against `Simplify`/`FullSimplify` (NS-2 §11.3), plus D1-real once G5 inputs exist.

---

## 5. Document and coordination actions

1. **Amend NS-2 to v2.1:**
   - ProofGarden-scalar becomes the data engine (§3 here);
   - action library v1 includes `merge_terms` and term-subset arguments;
   - a C++ runtime from Phase A0 onward (§8), with the Python search kept as the differential reference;
   - template-level splits;
   - cold-only Mathematica timing;
   - `factor` over ℚ only.
2. **Register PG-1** in the module's document list as subordinate to NS-2, with §3.2 of this audit as its errata.
3. **Add to `UPSTREAM_REQUESTS.md`:**
   - a C++ API / strategy hook for an external runtime;
   - a public `node_stats`, including a "rational function in symbols" flag (already computed inside `describe`, which also renders a preview);
   - fast batched evaluation at points modulo p, for edge checks.
4. **Parent `.gitignore`:** decide whether `wolf_neural_module/docs/` should be tracked.
5. **`reports/STATUS.md`:** append the findings of §2.

## 6. Open questions

1. **G5 real inputs:** which Dropbox folders (projects) may be scanned for D1-real (§7)?
2. **Goal forms:** which physics forms should goal reversal train first? For example: "partial fractions in `s`", "common denominator with factored denominator", "collected in `m²`".
3. **Integration patch:** apply the two-block parent patch (§8.2) directly after the first parent commit, or hand it to the kernel agent?

---

## 7. Real inputs from existing notebooks without re-running them (NS-023)

### 7.1 Principle

A saved Mathematica notebook already holds its results. Every displayed output is stored in the `.nb` file as box data in `Cell[BoxData[…], "Output"]`. These can be read **as data**: nothing in the notebook is evaluated, and no definitions, files or kernels from the original session are needed. Outputs of intermediate steps (after `D`, `Series`, `Coefficient`, `Together`, solving and substitutions) are exactly the messy expressions a simplifier should face.

### 7.2 Sources, in order of ease

| Source | How it is read | Evaluation risk |
|---|---|---|
| Results saved with `Put`/`>>` as `.m`/`.wl` data files (one expression per file) | Directly with WolfSymb `from_mathematica`; **no Mathematica needed** | None. Text is parsed, never run. Files containing definitions (`:=`, `Set`, `Get`) are detected and skipped |
| Output cells of `.nb` notebooks | A fresh Mathematica kernel (via Wolfbook or `wolframscript`) runs `Import[file, "Notebook"]`, then `MakeExpression[boxes, StandardForm]`, which returns `HoldComplete[expr]` | None if every step stays held (§7.4) |
| Wolfbook notebooks (`.wb`, `.vsnb`, `.evsnb`) | Wolfbook's notebook reader returns stored outputs | None |
| `.mx` dumps | Not read: loading them restores definitions, which is evaluation | Skip |

### 7.3 Pipeline

1. **Inventory (Python, no Mathematica).** Walk only the Dropbox folders the owner allows. Record path, size, modification time and SHA-256 of each `.nb`/`.m`/`.wl`/`.wb` file. Dedupe identical files; Dropbox holds many copies such as "v2" and "old". Note that reading an online-only Dropbox file downloads it, so start with folders that are available offline.
2. **Extraction (one fresh kernel per batch of notebooks, with time and memory limits).** For each output cell, keep:
   - the cell index and `CellLabel`;
   - the stored output's InputForm, produced from the held expression;
   - the *text* of the preceding input cell, kept for classification only and never evaluated.

   Skip cells that are suppressed, graphics, `Dynamic`, or that only hold the "large output was generated" placeholder: their content was never saved.
3. **Import into WolfSymb.** Run `from_mathematica` on each string, then:
   - validate against the supported fragment;
   - measure `leaf_count`;
   - compute the canonical digest;
   - dedupe across all notebooks.

   Map indexed variables such as `x[1]` and `Subscript[x, 1]` to plain symbols.
4. **Bucket by domain.** Rational functions go to D1 now. Expressions with `Sqrt`/`Root` go to D3, with `Log`/`PolyLog`/`Zeta`/harmonic sums to D4, and with noncommutative products to D5. This gives a ready inventory for later domains.
5. **Classify.** If the producing input cell applied `Simplify`, `FullSimplify`, `Factor`, `Together`, `Apart` or `Collect`, tag the output `mma_transformed`. It is Mathematica's answer to an earlier expression and may serve only as an evaluation reference, never as a label.
6. **Store locally.** Rows go under `data/real/`, which git ignores. The manifest records file hashes and cell indices, never expression text. Nothing leaves the machine.

### 7.4 Safety rules for the extraction script

- Never call `ToExpression`, `Get` or `NotebookEvaluate` on notebook content.
- Use `MakeExpression` and `Uncompress[…, HoldComplete]` only, and convert to text via a `HoldAll` function, so nothing is released.
- Whitelist heads before export: arithmetic, numbers, symbols and a fixed list of mathematical functions. Anything else, such as `InterpretationBox` payloads, `TemplateBox` with code, or `Dynamic`, is dropped.
- Accept `TraditionalForm` outputs only if `MakeExpression` succeeds and the result round-trips through WolfSymb's printer and parser to the same digest; otherwise tag them low confidence.

### 7.5 How the data is used

| Use | Allowed now | Reason |
|---|---|---|
| **D1-real test set** (frozen, evaluation only) | Yes | Real problems; no training on them |
| **Statistics for synthetic templates**: variable counts, degree profiles, denominator factor structure, size distribution, recurring patterns such as propagator products | Yes | Makes G1–G4 and the garden factories resemble real work without copying expressions |
| **Training on the extracted expressions themselves** | Only after a licence review | Stored outputs were produced by Mathematica; NS-2 keeps Mathematica-generated content out of training until the terms are reviewed |

**Splits:** group by project folder, so all versions of one calculation stay together. Cap the number of expressions per notebook so that no single notebook dominates. D1-real starts as **test only**.

---

## 8. C++ runtime from now on (NS-C01–C04)

### 8.1 Decision

The search core moves to C++ now, not after the network exists. The profile in §2.2 shows that Python bookkeeping, not algebra, dominates the cost. The search scaffold (state store, actions, executor, B2/B3/B4, garden graph builder) does not depend on the network's architecture, so porting it now is not wasted work. Network inference joins the same runtime in Phase E, while the NumPy reference keeps the architecture easy to change.

| Stays in Python | Moves to C++ (`wolfsymb._core.neural`) |
|---|---|
| Experiment orchestration, CLI, reports | State store with per-node memo (validation, statistics, digests) |
| Garden database (SQLite), labels, splits, manifests | Action enumeration, including term-subset proposals |
| MLX training; NumPy reference model (the specification) | Executor: op at a node, rebuild, trace |
| Mathematica harness | B2 best-first, B3 MCTS, B4 exhaustive, garden graph expansion with per-edge timings |
| **Independent checker** (exact `Fraction` evaluation), applied to final results and admitted garden endpoints | Fast per-edge check by evaluation modulo random primes |
| Python B2, kept as the differential reference | Feature extraction to NumPy arrays; network inference (Phase E) |

The checker staying in Python is deliberate. The independent check should share no code with the search it checks.

### 8.2 Linking to the kernel: integrated build (decided 23 October 2026)

**Why the integrated extension is selected.** The kernel builds `wolfsymb_core`
as a static library. Compiling a second copy of the kernel risks distinct
interning tables. `NB_STATIC` itself does not isolate nanobind type registries:
compatible extensions can share bindings (nanobind FAQ, inter-extension ABI).
The integrated extension avoids duplicating kernel state and ABI coordination.
The original failure scenarios require distinct kernel instances or incompatible
binding ABIs, not merely `NB_STATIC`:

- `wolfsymb.Expr` objects could not be passed to it, because the types are unknown to its registry;
- nodes it created would be interned in a different table. The kernel's rule "L0-equal ⇔ same pointer" would then silently fail.

**Decision.** The runtime is compiled **into `wolfsymb._core`** as an optional submodule `wolfsymb._core.neural`. There is one kernel instance, so `Expr` objects pass directly with zero copies and pointer identity holds.

- **Source ownership:** the runtime sources stay in `wolf_neural_module/cpp/` and are owned by this module. The parent contributes only a build option and one binding call.
- **Parent footprint (proposed patch):**

  ```cmake
  # CMakeLists.txt
  option(WOLFSYMB_WITH_NEURAL "Build the neural simplifier runtime (wolf_neural_module/cpp)" OFF)
  if(WOLFSYMB_WITH_NEURAL)
    add_subdirectory(wolf_neural_module/cpp)   # defines wolfsymb_neural_rt (static; links wolfsymb_core)
  endif()
  # … inside if(WOLFSYMB_BUILD_PYTHON), after target_link_libraries(_core …):
  if(WOLFSYMB_WITH_NEURAL)
    target_link_libraries(_core PRIVATE wolfsymb_neural_rt)
    target_compile_definitions(_core PRIVATE WOLFSYMB_WITH_NEURAL)
  endif()
  ```

  ```cpp
  // bindings/module.cpp
  #ifdef WOLFSYMB_WITH_NEURAL
  #include "neural/bind.hpp"
  #endif
  // … at the end of NB_MODULE(_core, m):
  #ifdef WOLFSYMB_WITH_NEURAL
      wolfsymb::neural::bind(m.def_submodule("neural"));
  #endif
  ```

  Build with `uv pip install -e . -C cmake.define.WOLFSYMB_WITH_NEURAL=ON`.
- **The default stays off.** The kernel builds, tests and ships unchanged without the module. The no-neural path is the kernel's normal CI path.
- **The runtime depends only on kernel headers, FLINT and Apple Accelerate**, a system framework. No ML framework is linked, so N-1's invariant holds: the core never depends on an ML runtime.
- **Python side:** `wolfsymb_neural` stays a separate package for training, data and evaluation. It uses `wolfsymb._core.neural` when present and falls back to its Python search otherwise.
- **C++ tests:** Catch2 tests for the runtime are built when the option is on, under the sanitizers the parent already supports (`just asan`, `just tsan`).

**Rules:**

- `neural/kernel_bridge.hpp` is the only runtime file that includes kernel headers.
- The runtime never modifies kernel semantics. It calls kernel operations and builders only.
- FLINT stays dynamic, as ADR-002 requires.

### 8.3 Risks

| Risk | Mitigation |
|---|---|
| Kernel internals change under the bridge (another agent owns them) | One bridge file; the runtime builds in the kernel's own CMake, so breakage shows up immediately; differential tests on every kernel update |
| Concurrent edits to parent files by two agents | The parent patch is two small guarded blocks, applied once and reviewed by the kernel agent. **Make the first parent commit before applying it**: the parent repository currently has no commits, so there is no way to review or revert |
| C++ and Python behaviour diverge | NS-C04 identical-trace tests; Python replay of every C++ trace |
| The neural build slows kernel development | The option is off by default; the kernel's CI runs without it |

### 8.4 Next integration steps

1. **Initial parent commit**, by the owner or the kernel agent, so the integration patch is reviewable.
2. **Apply the two-block patch (§8.2)** and add `wolf_neural_module/cpp/` with a stub `bind()` exposing `version()` and `ping(expr) -> expr`, proving that live `Expr` objects round-trip.
3. Port the state store, actions and B2 (NS-C03, NS-010–013), then the differential tests (NS-C04).
4. Later, a C++ strategy interface in the kernel's `simplify` (propose and estimate), implemented by the runtime. This is the production entry point (NS-2 §14).

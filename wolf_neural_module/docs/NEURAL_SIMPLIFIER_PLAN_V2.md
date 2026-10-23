---
id: NS-2
title: "WolfSymb Neural Simplifier — Plan v2"
version: 2.1
status: active-research-roadmap
date: 2026-10-23
requires:
  - id: V1
    sections: ["§5.2 polynomials and rational functions", "§5.6 what simplify means", "§7 benchmarks", "§8 testing"]
  - id: PLAN-V4
    sections: ["§3.2 L3 simplify", "§3.11 trust levels", "§8 catalogue 014"]
related:
  - {id: PG-1, kind: scalar-data-engine}
  - {id: NS-AUDIT-1, kind: execution-roadmap}
  - {id: ETA-1, kind: later-domain}
  - {id: TL-1, kind: later-integration}
supersedes:
  - N-1   # WolfSymb_Neural_Module_Development_Plan.md
  - NN-EXEC-1   # IMPLEMENTATION_PLAN.md
---

# WolfSymb Neural Simplifier — Plan v2 (NS-2)

## v2.1 amendments (governing where earlier sections differ)

- NS-AUDIT-1 orders delivery A0 → A → C → D → F, with B parallel to A and
  native inference E parallel to D. PG-1 is the subordinate scalar data engine;
  use real kernel macro-actions, not a separate toy algebra or CLI.
- The optional C++ runtime starts in A0, remains under `wolf_neural_module/cpp`,
  and is linked into the existing `_core.neural` submodule. The parent baseline
  is maintainer-owned. Python remains the differential reference and independent
  endpoint checker; MLX is never a dependency of the core.
- Action v2 includes merge_terms with bounded term-subset proposals,
  factor_content, numerator/denominator transformations, collect and apart.
  Real rational coefficients over Q are the supported initial domain.
- Initial goals are minimum LeafCount and common denominator with factored
  polynomial parts. Goal attainment, completeness and optimality are separate.
- Splits hold out whole templates. Existing v0 seed splits are plumbing fixtures.
  Timing claims use cold Mathematica runs only, on matched end-to-end budgets.
- ProofGarden stores verified graphs in SQLite plus content-addressed CBOR.
  Every edge needs exact kernel equality; every admitted endpoint needs an
  independent check, plus deterministic modular checks of 5% of edges.
  Independent-check statuses are explicit; no production certificate is claimed.
- Persist unresolved/censored labels, measured operation costs and inverse-
  scramble controls. Mathematica outputs and real notebook extraction remain
  evaluation-only. Existing USP/headline gates remain unchanged.
- Module design documents are tracked. Resource and extraction defaults are
  recorded in the module document index.

## 0. Summary

**Unique selling point:** WolfSymb simplifies expressions with a *learned search policy* driving *exact, fast kernel operations*. The network decides **what to try next, where, and whether it is worth the time**. The C++/FLINT kernel performs every transformation exactly, so the network can make results smaller and faster to find, but can never make them wrong.

**Thesis.** Mathematica's `Simplify`/`FullSimplify` tries a fixed repertoire of transformations on subexpressions and keeps the simplest result, within a time limit. Its two weaknesses are (1) generic, slow tree rewriting and (2) blind, hand-tuned search order. WolfSymb's kernel addresses (1). The neural simplifier addresses (2): with a learned policy, value and cost model, the same time budget explores the few promising branches instead of many hopeless ones.

**Headline goal** (targets fixed after the M0 baseline, §11): on a frozen benchmark of physics-shaped rational-function simplification,

- results **at least as simple as `FullSimplify`** on ≥ 90 % of tasks and **strictly simpler** on ≥ 30 %;
- **≥ 10× less median time** to reach `FullSimplify`'s quality;
- **the network is demonstrably the reason**: at equal wall time it beats the same search without the network (the ablation gate, §11.2). Without this gate the USP is not claimed.

**Soundness never depends on the network.** Every step is an exact kernel operation; every returned result is checked against the input independently of the search.

---

## 1. What changed from N-1 / NN-EXEC-1

| Topic | N-1 / NN-EXEC-1 | NS-2 | Why |
|---|---|---|---|
| Goal | Prove a ranker beats greedy on toy rewriting | Beat Mathematica's `Simplify`/`FullSimplify` on quality and time, with the network as the demonstrated cause | The product claim must be measured against the real competitor |
| Kernel | Python toy kernel; real kernel only at M6 | **The real WolfSymb kernel from day one**, used read-only | The kernel now exists (§2); a toy kernel duplicates it and is too slow for data generation |
| Action space | Micro-rewrites (distribute one product) | **Macro-operations at subexpressions** (`factor`, `together`, `apart(v)`, `collect(v)`, …); micro-rules only for relation domains later | Short trajectories; each step is a fast FLINT call; the network's overhead is paid rarely |
| First domain | Toy ring factor/expand; Clifford contractions | **Compact forms of multivariate rational functions** | Factor/expand and γ-contractions have complete deterministic algorithms; *compact form* is a genuine combinatorial search problem where `FullSimplify` is slow and suboptimal |
| Model input | 128-token prefix sequence | **Two-stage graph encoder**: cached bottom-up embeddings of DAG nodes + global attention over candidate nodes and *variable entities* | Scales to expressions with 10⁴–10⁶ terms; invariance under renaming is by construction |
| Model heads | Policy (+ value later) | **Policy, value, cost (time and output size), stop** | The cost head is what makes search time-aware: never start a `factor` that will take a minute |
| Training signal | Reverse scrambles | **Teacher search → behavioural cloning → expert iteration (AlphaZero-style)**; scrambles only as one generator | Reverse scrambles teach the generator; search teachers and self-improvement teach simplification |
| Verification | Per-step certificates via toy checker | **Exact ops + independent end-to-end equivalence check** (kernel `equivalent` + module-side random-point evaluation) + recorded domain conditions | For rational functions equality is decidable and cheap; per-step proofs add cost without adding trust |
| Gates | S1: 10 pp over greedy on a toy family | Ablation gate + Mathematica gate + soundness gate (§11) | Measure what we claim |

**Kept from N-1:** the network never decides truth, invents rules or changes context; no Mathematica outputs in training or model selection; `.safetensors` + JSON manifests, no pickle; splits by family, never by row; deterministic fallback when no model or no MLX is present; MLX on the M5 Max for training; honest reporting of budget exhaustion and incompleteness.

---

## 2. Current state of WolfSymb (inspected 22 October 2026)

The parent maintainer owns deterministic kernel semantics. This module uses
the existing optional integration hooks after the maintainer's baseline commit;
any further semantic/kernel work is recorded in `docs/UPSTREAM_REQUESTS.md`.

| Capability | State | Use here |
|---|---|---|
| Hash-consed DAG, L0, `head`/`args`/`kind`/`children` | Available | State representation, transposition keys, structural edits |
| `expand` (budgeted), `together`, `cancel`, `fraction`, `factor`, `gcd_poly`, `coeff`, `degree` | Available | Core macro-actions and cheap features |
| `substitute`, `replace` | Available | Apply an action at a subexpression (replace all occurrences of that hash-consed node, which is valid because they are equal) |
| `equivalent` (tri-state with witnesses), exact `evaluate`, ball numerics | Available | End-to-end checking |
| `describe` (`terms`, `unique_nodes`, `tree_size`, `depth`, …), `term_count` | Available | Cheap features and complexity measures |
| `series`, `asymptotic`, `limit`, `diff`, `jacobian` | Available (README is out of date) | Generators of natural, messy inputs |
| Mathematica InputForm/FullForm import and export | Available | Benchmark harness |
| Differential harness (`tests/differential`, Wolfbook or wolframscript) and paired benchmarks (`tests/benchmarks/bench_kernel.py`) | Available | Pattern for the Mathematica comparison runner |
| `apart`, `collect` | Planned (V1 §5.6), not in the API | Needed actions; provisional module-side versions until upstream |
| `simplify` (PLAN-V4 catalogue 014, L3, "heuristic") | Not implemented | Becomes a baseline when it lands; the neural strategy plugs in beside it (§14) |
| Quotient rings / algebraic relations, noncommutative algebras | Planned (V1 M3) | Later domains D3, D5 |
| η-module | In development (ETA-1) | Later domain D4 |
| TL-1 transformation language | Placeholder | Not a dependency of NS-2 |

**Upstream requests (initial list).** None blocks M0–M3, because the module has provisional versions of each.

1. `apart(expr, var)` and `collect(expr, vars, coeff_transform=None)` in C++.
2. Budgets and cooperative cancellation on `factor`, `together`, `cancel`, `gcd_poly` (as `expand` already has).
3. A stable cross-process expression digest (for now the module hashes the CBOR serialisation).
4. A cheap polynomial-statistics call on a node: degree vector, number of terms, maximum coefficient bit size, content. This avoids Python-level loops.
5. A simplify-strategy hook (§14) once the deterministic `simplify` exists.

---

## 3. Problem definition

**Input:** an expression `E`, a context (assumptions, characteristic), a goal `G` and a budget `B` (wall time, memory, nodes).

**Goal `G`:** minimise a complexity measure `C_G`, optionally subject to a hard form constraint (for example "polynomial in `x` with factored coefficients" or "common denominator"). Measures are versioned:

| Measure | Definition | Use |
|---|---|---|
| `leaf_count` | Mathematica-compatible LeafCount on the exported FullForm | Primary cross-system quality measure |
| `mma_default` | LeafCount-like with larger integers counted as more complex, matching the documented default `ComplexityFunction` as closely as can be checked | Secondary; validated against Mathematica on fixtures |
| `dag_size`, `term_count`, `depth` | From `describe` | Internal objectives and features |

**Output:** the simplest expression found within `B`, its replay trace (list of macro-actions), the measured complexity before and after, the checker verdict, recorded domain conditions, and statistics (time in kernel / network / checker, states expanded, stop reason). Search is **anytime**: whenever the budget runs out, the best result so far is returned.

**Trust.** Output equality with the input carries the kernel's verdict (`exact` when `equivalent` proves it). The search itself is `heuristic` in PLAN-V4 §3.11 terms: it makes no claim of optimality. Nothing is ever promoted above what the checker established.

---

## 4. Architecture

```text
             expression + context + goal + budget
                              │
                 ┌────────────▼────────────┐
                 │  State builder          │  hash-consed DAG → candidate nodes,
                 │  (kernel, read-only)    │  variable entities, cheap stats
                 └────────────┬────────────┘
                              │
        ┌─────────────────────▼─────────────────────┐
        │  Neural network (the USP)                 │
        │  stage A: cached bottom-up node encoder   │
        │  stage B: global attention over candidate │
        │           nodes × variables × goal/budget │
        │  heads: policy · value · cost · stop      │
        └─────────────────────┬─────────────────────┘
                              │ priors, values, predicted costs
                 ┌────────────▼────────────┐
                 │  Search                 │  neural best-first (production)
                 │  anytime, time-aware    │  PUCT-MCTS (training / max quality)
                 └────────────┬────────────┘
                              │ chosen (node, op, args)
                 ┌────────────▼────────────┐
                 │  Action executor        │  exact WolfSymb ops (FLINT)
                 └────────────┬────────────┘
                              │
                 ┌────────────▼────────────┐
                 │  Independent checker    │  equivalent + random-point eval
                 └─────────────────────────┘
```

The network sees features and returns scores. It has no handle on the kernel and cannot construct expressions.

---

## 5. Action space: macro-operations at subexpressions

An action is `(node, op, args)`: apply `op` to the subexpression `node` (identified by its hash-consed identity), then rebuild the parent via `replace`. All ops are exact.

| Op | Args | Source | Notes |
|---|---|---|---|
| `expand` | — / `in_vars` | kernel | Budgeted |
| `together` | — | kernel | |
| `cancel` | — | kernel | Records removed denominator factors as domain conditions |
| `factor` | — | kernel | Over ℚ(i) as the kernel defines |
| `factor_content` | — | module (via `gcd_poly`) | Numeric and monomial content only; cheap |
| `apart` | `var` | module (provisional) → kernel | Partial fractions in one variable |
| `collect` | `var(s)`, `coeff_op ∈ {id, factor, together}` | module (provisional) → kernel | Coefficient post-processing gives "collect in x, factor coefficients" |
| `horner` | `var` order prefix | module | Nested form of a polynomial |
| `split_sum` | grouping (from `collect` or common-denominator classes) | module | Lets the search work on parts of a large sum |
| `num_den` | `op` applied to numerator or denominator | module (via `fraction`) | |
| `substitute_back` | common-subexpression abbreviation | later | Only if the output may contain abbreviations |

**Applicability masks** are computed cheaply (for example `apart(v)` only when `v` appears in a denominator; `factor` skipped on a node already marked irreducible in the memo). Masks are deterministic; the network only ranks what the mask allows.

**Branching** is about (candidate nodes ≤ 256) × (ops ≈ 10) × (variables ≤ 16). The policy factorises as `p(node) · p(op | node) · p(var | node, op)`, which keeps this tractable.

**Relation domains (D3–D5)** add rule-based micro-actions (reduce modulo a relation, apply a shuffle or stuffle identity) under the same `(node, op, args)` protocol.

---

## 6. The neural network — core component

### 6.1 State representation

The state is a heterogeneous graph built from the DAG:

- **Expression nodes** (unique DAG nodes). Features: kind (`add`, `mul`, `pow`, `number`, `symbol`, function head), arity, log term count, total degree, depth, log coefficient bit size, `tree_size`/`unique_nodes`, polynomial-or-rational flag, memo flags ("already factored", "known irreducible").
- **Polynomial blocks.** A subtree that is a polynomial with more than `K` terms (initially 64) is not unfolded into its terms. It becomes one node with summary statistics: number of terms; degree vector; per-variable degree histogram; sparsity relative to the dense size; coefficient height statistics; content. This is what lets the model handle 10⁴–10⁶-term inputs at constant cost.
- **Variable entities.** One per free symbol, with features only and **no name embedding**: assumptions, occurrence counts, maximum degree in numerators and denominators, whether the goal designates it. Edges `node ↔ variable` carry the variable's degree in that node.
- **Goal and budget tokens:** complexity measure, form constraint, log remaining time, domain flags.

Because variables carry no names and commutative children are aggregated with permutation-invariant pooling, **renaming variables and reordering commutative terms cannot change the output**. This holds by architecture, not by data augmentation. Noncommutative domains later add positional edges.

### 6.2 Encoder: two stages

**Stage A — bottom-up and cached.** `h(n) = MLP(features(n), POOL{h(c)} over children, POOL{deg-weighted variable stats})`, with pooling made of sum, max and attention. The variable statistics in this stage are *local* (degree profiles within `n`), so `h(n)` depends only on the subtree. It is cached **by the kernel's node identity across states and across problems**. After an action, only the new nodes and their ancestors are encoded; the encoder's marginal cost per search step is therefore small. This is the main performance trick and relies directly on hash-consing.

**Stage B — global, per state.** A small transformer over (a) up to 256 candidate nodes chosen deterministically (root, nodes by size, recently changed nodes, ancestors of changed nodes), (b) the variable entities, and (c) the goal and budget tokens. Cross-attention between node and variable tokens gives each (node, variable) pair a context-aware representation. When the candidate set is truncated, `enumeration_complete = false` is recorded.

### 6.3 Heads

| Head | Output | Trained on |
|---|---|---|
| **Policy** | Logits for `(node, op)` and `(node, op, var)` (bilinear node × variable) | Teacher action sets; MCTS visit distributions |
| **Value** | Categorical distribution over `log₂(best reachable C / current C)` for the remaining budget class | Teacher and MCTS outcomes |
| **Cost** | Predicted `log time` and `log output size` for each `(node, op)` | **Measured timings of every executed op**: cheap, abundant supervision, with censored loss for timeouts |
| **Stop** | P(no further improvement within budget) | Teacher trajectories |

The cost head is the second half of the USP. Mathematica cannot tell that a `Together` will take 40 s before it starts; a learned cost model can, and the search uses that to rank options by **expected gain per expected second**.

### 6.4 Sizes

| Config | Stage A | Stage B | Parameters (target; the code counts them) | Role |
|---|---|---|---|---|
| `ns-s` | 3 layers, width 64 | 2 layers, width 128, 4 heads | ≈ 0.5 M | Pipeline and first ablations |
| `ns-m` | 4 layers, width 128 | 4 layers, width 256, 8 heads | ≈ 3 M | Main model |
| `ns-l` | 6 layers, width 192 | 6 layers, width 384 | ≈ 15 M | Only if `ns-m` saturates on validation |

**Design constraint, not a promise:** network time ≤ 25 % of total wall time at the benchmark median. If it is exceeded, shrink stage B, batch more, or move inference into C++ (§6.5).

### 6.5 Inference runtime

1. **NumPy CPU reference** — the deterministic production default for reproducibility.
2. **MLX** — training and batched evaluation during MCTS self-play.
3. **C++ runtime (later, M7)** — a few hundred lines of plain matrix code in an optional `wolfsymb_neural_rt` library, so that in-kernel calls avoid Python. The core kernel never links an ML framework.

The NumPy and MLX outputs must match on golden fixtures within a stated tolerance. Ranking uses quantised scores with ties broken by node digest (NN-EXEC-1 §4.3), so a fixed checkpoint and fixed input give the same decisions on CPU.

---

## 7. Search

### 7.1 Production: neural best-first (anytime)

The priority queue is ordered by `predicted gain / predicted time`. Gain comes from the value head of the child state, or from the policy prior until the child is evaluated; time comes from the cost head. Children are evaluated in batches, so one network call scores many states.

- The transposition table is keyed by the expression digest and the goal.
- A global memo stores per-node results ("best known form of node `h` under measure `m`") and is shared across tasks and runs. It is the kernel's hash-consing put to work.
- Temporary growth is allowed up to an explicit factor.
- Stop reasons: `goal_reached` (if a form constraint exists), `stop_head_confident`, `frontier_exhausted`, `budget_exhausted`, `cancelled`.

### 7.2 Training and maximum quality: PUCT-MCTS

Use AlphaZero-style PUCT with policy priors, value backups and progressive widening over `(node, op, var)`. Kernel operations run in a worker pool and leaf evaluations are batched on the GPU. MCTS is used to generate expert-iteration targets and as the `quality` mode for users willing to wait.

### 7.3 Deterministic baselines in the same action space

| ID | Search | Purpose |
|---|---|---|
| B0 | Input unchanged | Floor |
| B1 | Best of {`expand`, `together`, `cancel`, `factor`} at the root; later the kernel's own `simplify` | What a non-search CAS user gets |
| **B2** | Best-first with a hand-written heuristic (term count, degree, op cost table) | **The ablation reference** — same actions, same executor, no network |
| B3 | PUCT-MCTS with uniform priors and a heuristic value | Shows what learned priors add to MCTS |
| B4 | Exhaustive search to depth `d` on small inputs | Ground truth for small problems |

B2 and B4 are also the **teachers** for the first training round.

---

## 8. Training

### 8.1 Data generators (all exact, kernel-driven, seeded)

| ID | Generator | What it teaches |
|---|---|---|
| G1 | **Compact seed → uglify:** sample a compact expression (nested products and sums of low-degree factors, partial fractions, collected forms) and apply random macro-ops that grow it (`expand`, `together`, `collect` in another variable, multiply numerator and denominator by a cancelling factor, …) | Recovery with a known upper bound on achievable complexity |
| G2 | **Physics-shaped rational functions:** propagator-like denominators in kinematic variables (`s`, `t`, masses, `ε`), sums of Feynman-parameter-like terms, Zhukovsky-style rational expressions without relations | In-distribution realism |
| G3 | **Natural swell:** `diff`, `series` coefficients, `jacobian` entries and `together` of sums produced by the kernel itself | Real outputs that need simplifying |
| G4 | **Blow-up traps:** inputs where `expand` or `together` explode | Cost and stop heads learn when *not* to act |
| G5 | **User corpus (opt-in):** problem *inputs* exported from the group's notebooks via Wolfbook, with provenance | Transfer to real work; never Mathematica-simplified outputs as labels |

**Splits.** Families are assigned to train / validation / test before any descendants are generated. Deduplication and leakage audits use the canonical rational form (`together` + `cancel`): two inputs with the same canonical form are the same problem. Strata: size (leaves 10² / 10³ / 10⁴ / 10⁵⁺), number of variables, generator family, and the held-out compositions.

### 8.2 Labels

- **Behavioural cloning (round 0):** the B2/B4 teachers, run with a large budget on many cores, record for each visited state the set of actions on best-found trajectories (multi-positive), the best complexity reached (value target, censored when the teacher stopped on budget), and **every op's measured time and output size** (cost targets).
- **Expert iteration (rounds 1…k):** network-guided MCTS with a larger budget than inference uses produces visit distributions and improved outcomes. Retrain on the union, weighting recent rounds. A new network is promoted only if it beats the current one on the **validation** suite at equal wall time. The test suite is never used for this.

### 8.3 Losses

```text
L = CE(policy, target distribution over masked legal actions)   # multi-positive or MCTS visits
  + λ_v · CE(value bins, outcome bin)                           # censored outcomes → lower-bound loss
  + λ_c · Huber(log time, log size)                             # censored timeouts → hinge
  + λ_s · BCE(stop)
```

Unknown or unexplored actions are masked out of negatives under partial teacher coverage, as in NN-EXEC-1 §7.2. States with no legal action are not trained on.

### 8.4 Curriculum

Begin with small inputs (≤ 200 leaves, ≤ 4 variables, depth ≤ 4 macro-ops), then grow size, variable count and uglification depth as validation solve-rate plateaus. Keep a fixed fraction of small tasks to prevent forgetting.

### 8.5 Compute on the M5 Max (128 GB)

- **Data and teacher generation** are CPU-bound in the kernel, which releases the GIL. Use a process pool and measure states per second before choosing corpus sizes.
- **Training** uses MLX on the GPU: float32 first, bf16 only after parity tests. Keep the working set under 24 GB initially and record active and peak memory.
- **Self-play** splits CPU workers (kernel ops) and the GPU (batched inference) and measures utilisation of both.
- Corpus planning range: 10⁵ states for round 0, growing to 10⁶–10⁷ only if validation keeps improving. All throughput and timing numbers are measured, never assumed.

### 8.6 Checkpoints

Weights are stored as `.safetensors` with a JSON manifest. The manifest records architecture, parameter count, feature-schema version, action-vocabulary version, complexity-measure versions, the WolfSymb version and digest, dataset and config digests, and evaluation report links. Loading checks shapes and finiteness and never executes code. Training-resume state (optimiser, RNG, sampler position) is stored in non-executable formats.

---

## 9. Correctness

1. **Every step is an exact kernel operation.** The network chooses; it never produces expressions.
2. **End-to-end check of every returned result:** `equivalent(input, output)` from the kernel, **plus** an independent module-side check by exact evaluation at random rational points (and modulo random primes for large inputs). A disagreement between the two checks is a release-blocking bug report, not a result.
3. **Domain conditions:** every `cancel` and `apart` records the removed factors. The result lists the conditions under which it equals the input, following the kernel's formal and analytic semantics (`docs_external/semantics.md`). Nothing is silently dropped.
4. **Replay:** every result carries its action trace. Re-running the trace on a fresh kernel must reproduce the result bit-for-bit.
5. **Fallback:** if the model is missing or incompatible, or a score is non-finite, B2 runs with a reported `fallback_reason`. The no-model path passes the same correctness suite.
6. **Mutation tests:** corrupted traces (wrong node, wrong variable, flipped sign in a substituted subexpression) must fail replay and checking.

---

## 10. Evaluation against Mathematica

### 10.1 Harness

The harness reuses the `tests/differential` pattern. The module exports each task in InputForm, and a Wolfram Language script, run through Wolfbook or `wolframscript`, does the following per task:

```wolfram
ClearSystemCache[];
{tS, rS} = AbsoluteTiming[TimeConstrained[Simplify[e], T, $Failed]];
{tF, rF} = AbsoluteTiming[TimeConstrained[FullSimplify[e], T, $Failed]];
{LeafCount[e], tS, LeafCount[rS], tF, LeafCount[rF]}
```

- WolfSymb outputs are imported back into Mathematica, so `LeafCount` is computed **by the same function on both sides**.
- Results are checked there as well, at evaluation time only, with `Together[a - b] === 0` or numerical checks.
- **Anytime curves:** Mathematica runs at `T ∈ {0.1, 1, 10, 100, 300} s`; WolfSymb records its best-so-far complexity over time. Compare the curves, not a single point.
- Record the Mathematica version, machine, and cold versus warm runs.

**Licence rule.** Mathematica results are used **only** to evaluate frozen test suites and for publication. They are never used as training labels, as teacher signals, or for checkpoint selection or tuning (N-1 §7.7). Review the applicable Wolfram terms before publishing benchmark comparisons.

### 10.2 Metrics

For each stratum, report:

- quality win / tie / loss versus `Simplify` and `FullSimplify` (on `leaf_count`);
- median complexity ratio;
- time to reach Mathematica's quality;
- area under the anytime curve;
- p50 / p95 latency;
- memory;
- network share of wall time;
- fallback rate;
- checker failures (must be 0);
- tasks where Mathematica returns `$Failed` within `T` and WolfSymb does not, and vice versa.

### 10.3 Benchmark suites

| Suite | Content | Size |
|---|---|---|
| `D1-dev` | G1–G4 validation families | ≈ 2,000 |
| `D1-test` | Held-out families + compositions + size extrapolation; frozen at M3 | ≥ 500 |
| `D1-real` | G5 inputs from group notebooks; frozen when collected | as available, ≥ 50 |
| `V1-simplify` | Simplification-type tasks from the V1 §7 benchmark suite, shared with the kernel agent | per V1 |

---

## 11. Targets and gates

Fix the targets **after M0** (as V1 does) and before looking at `D1-test`. Amendments are recorded with a date and a reason before the test run.

### 11.1 Soundness gate (always on)

Zero outputs that fail the end-to-end check, zero dropped domain conditions and 100 % trace replay. Any failure blocks every other gate.

### 11.2 Ablation gate — "the network is the USP" (M4)

On `D1-dev` and then `D1-test`, neural best-first versus **B2** with equal wall time *including* network time, three training seeds, confidence intervals clustered by family. At least one of these must hold:

- ≥ 10 percentage points more tasks reaching the best-known complexity, **or**
- ≥ 3× less median time to reach B2's final quality,

with no stratum worse than B2 by more than 2 points. **If this fails, the USP is not claimed.** Diagnose (labels, features, cost head, inference overhead) before scaling the model.

### 11.3 Mathematica gate — headline (M5)

On `D1-test`, with the provisional values from §0:

- quality ≥ `FullSimplify` on ≥ 90 % of tasks and strictly better on ≥ 30 %;
- median time-to-`FullSimplify`-quality ≥ 10× faster;
- no stratum with median time more than 2× `Simplify`'s (V1's "no task family more than 2× slower" spirit);
- reported separately on `D1-real`.

### 11.4 Integration gate (M7)

The kernel's no-model test suite passes without the neural extra; neural mode is opt-in; results preserve the kernel's trust vocabulary; the strategy hook is reviewed by the kernel agent.

### 11.5 Pivot rule

If after M2 the deterministic B2 already matches `FullSimplify` on nearly all of D1 with little headroom, move the main effort earlier to D3 (relations) or D4 (η / multiple zeta values), where search depth is larger. Report the D1 result honestly.

---

## 12. Milestones

Durations are indicative for one agent working on this module; each milestone ends on evidence, not on a date.

| Milestone | Work | Exit evidence | Indicative |
|---|---|---|---|
| **M0 Harness and baselines** | Package skeleton depending on `wolfsymb`; complexity measures validated against Mathematica `LeafCount`; Mathematica runner; first `D1-dev` from G1–G3; B0/B1 numbers | Baseline table versus `Simplify`/`FullSimplify`; targets in §11.3 confirmed or amended | 1–2 weeks |
| **M1 Actions and deterministic search** | Action library (§5) incl. provisional `apart`/`collect`/`horner`; executor with replay; independent checker; B2, B3, B4; trace format | All results checked and replayable; B2 report versus Mathematica; headroom estimate (§11.5) | 2–3 weeks |
| **M2 Data engine** | Generators G1–G4, family splits, leakage audit, teacher runs, timing capture, sharded datasets with manifests | Reproducible 10⁵-state corpus; generation throughput measured; zero leakage findings | 2 weeks |
| **M3 Network v0** | State builder; stage A cache; stage B; four heads; MLX training and NumPy inference with parity tests; checkpoints; BC round 0 | Trained `ns-s`; heads beat trivial predictors on validation; inference cost measured; `D1-test` frozen | 3–4 weeks |
| **M4 Neural search and ablation** | Neural best-first, batching, memo; cost-aware priority; ablation study | **Ablation gate §11.2** decided | 2–3 weeks |
| **M5 Expert iteration and headline** | PUCT-MCTS self-play loop, promotion on validation, `ns-m`; full Mathematica evaluation | **Mathematica gate §11.3** decided; report with anytime curves and failure analysis | 4+ weeks |
| **M6 Large expressions** | Polynomial-block encoding at 10⁵⁺ terms, `split_sum`, parallel subtree search, memory limits | Size-extrapolation strata reported | 2–3 weeks |
| **M7 Integration** | Strategy hook in WolfSymb `simplify` (via the kernel agent), optional C++ inference runtime, packaging as an optional extra | Integration gate §11.4 | 2–3 weeks |
| **M8+ Domains** | D3 relations → D4 η / MZV → D5 noncommutative → D6 exp/log/trig with assumptions | Per-domain ablation and Mathematica gates | per domain |

---

## 13. Domain roadmap

| Domain | Why the network helps | Depends on |
|---|---|---|
| **D1 Rational functions — compact forms** | Choosing variable orders for `collect`/`apart`/`horner`, which parts to factor, and when not to `together` is combinatorial; canonical forms are often far larger than the best compact form | Kernel today |
| **D2 Very large expressions** | Deciding where to spend time across 10⁵ terms; the cost head and memo dominate | Kernel today; upstream requests 2 and 4 |
| **D3 Algebraic relations** (Zhukovsky `x±`, square roots) | The goal is the *smallest representative*, not the Gröbner normal form; which reductions and substitutions to apply is a search | Kernel quotient rings (V1 M3) |
| **D4 η-functions / MZVs / polylogarithms** | Shuffle/stuffle identities have huge canonical bases; finding compact combinations is the problem studied by Shih (2026) and Dersy–Schwartz–Zhang | ETA-1 |
| **D5 Noncommutative / Clifford** | Grouping after normal ordering; the network adds positional edges | V1 noncommutative algebras |
| **D6 exp / log / trig with assumptions** | Branch-aware rewriting with guards | Kernel guards and assumptions |

Each domain extends the action vocabulary and feature schema with new versions. Older checkpoints declare which versions they support and are rejected otherwise.

---

## 14. Integration with WolfSymb

- **Standalone API (from M1):** `wolfsymb_neural.simplify(expr, goal=..., budget=..., model=None | path, mode="fast" | "quality")` returns `SimplifyResult(value, trace, complexity_before, complexity_after, check, conditions, stats, model_digest, fallback_reason)`.
- **Kernel hook (M7, proposed to the kernel agent):** `wolfsymb.simplify(expr, strategy=...)`, where a strategy implements `propose(state) -> ranked actions` and optionally `estimate(state)`. The kernel keeps execution, checking and trust. The neural package is an optional extra (`wolfsymb[neural]`). The kernel's deterministic `simplify` stays the default until the integration gate passes.
- **Agents and Wolfbook:** results expose the trace, per-step complexity and timing, so a notebook can show *why* a form was chosen.

---

## 15. Repository layout

The module stays a nested Python package with no nested `.git`, as before.

```text
wolf_neural_module/
  pyproject.toml   README.md
  docs/            NEURAL_SIMPLIFIER_PLAN_V2.md  UPSTREAM_REQUESTS.md  DECISIONS.md
                   (N-1 and NN-EXEC-1 kept for history)
  configs/         data/*.yaml  model/ns-s.yaml ns-m.yaml  search/*.yaml  eval/*.yaml
  src/wolfsymb_neural/
    kernel.py            # the only module that imports wolfsymb; thin, typed wrapper
    measures.py          # leaf_count, mma_default, dag_size …
    actions/             # op library, masks, provisional apart/collect/horner
    state.py             # DAG → candidate nodes, variable entities, features
    check.py             # independent checker, domain conditions, replay
    search/              # best_first.py  mcts.py  baselines.py  memo.py
    data/                # generators/, teacher.py, splits.py, shards.py
    model/               # encoder_a.py encoder_b.py heads.py config.py
    backends/            # numpy_ref.py  mlx_backend.py
    train/               # bc.py  expert_iteration.py  losses.py  checkpoint.py
    eval/                # mathematica_runner.py  report.py  anytime.py
    cli.py               # `wsn` entry point
  benchmarks/      suites/ (frozen task lists + digests), wl/ (Mathematica scripts)
  tests/           unit/ property/ replay/ mutation/ parity/ mac_smoke/
  data/  runs/  models/  reports/     # generated; not tracked
```

**CLI** (to implement): `wsn system check`, `wsn bench mathematica`, `wsn baseline`, `wsn generate`, `wsn teach`, `wsn train`, `wsn selfplay`, `wsn evaluate --compare b2,simplify,fullsimplify`, `wsn simplify "<expr>"`, `wsn inspect-checkpoint`.

---

## 16. First tickets

| Ticket | Task | Done when |
|---|---|---|
| NS-001 | Package skeleton; `kernel.py` wrapper over the installed parent `wolfsymb`; `wsn system check` (arm64, MLX, wolfsymb version) | Imports without MLX; reports versions |
| NS-002 | Complexity measures; fixture cross-check against Mathematica `LeafCount` | Exact agreement on ≥ 200 fixtures |
| NS-003 | Mathematica runner (InputForm out, timings and LeafCount back, cache cleared, `TimeConstrained` grid) | Reproduces `bench_kernel.py`-style timings for 20 tasks |
| NS-004 | G1–G3 generators v0 and `D1-dev` v0 with family splits | 2,000 tasks with manifests |
| NS-005 | Action library v0 + executor + replay + independent checker | Every action on `D1-dev` replays and checks; mutation tests fail as expected |
| NS-006 | B0/B1/B2 baselines and first report versus Mathematica | M0/M1 report; §11 targets confirmed |
| NS-007 | `UPSTREAM_REQUESTS.md` with the list from §2, handed to the kernel agent via the user | Filed |
| NS-008 | State builder + stage A cache + parity harness | Golden features stable; cache hit rate measured on B2 runs |

The first runnable vertical slice is NS-001 → NS-006: a checked, Mathematica-benchmarked deterministic macro-search. It is the network's scaffold, teacher and ablation reference.

---

## 17. Risks

| Risk | Mitigation |
|---|---|
| B2 already matches Mathematica; little headroom for the network | Measured at M1; pivot rule §11.5 |
| Network overhead eats the gain | Stage A cache, batching, cost-aware search, 25 % time-share constraint, C++ runtime later |
| Model learns the generators, not simplification | Family splits, G5 real inputs, expert iteration from search rather than scrambles, size extrapolation strata |
| Python orchestration is too slow for search on small inputs | Profile at M1; move the hot loop (state building, masks) into C++ via upstream request or a module-side extension |
| Kernel API changes under us | Single `kernel.py` wrapper; WolfSymb version and digest in manifests; contract tests |
| Provisional module-side `apart`/`collect` are slow or subtly different from the later kernel versions | Upstream request; differential tests between the provisional and kernel versions when they land |
| Mathematica comparison disputed | Same `LeafCount` on both sides, anytime curves, cache cleared, versions recorded, all scripts published |
| Licensing (Wolfram terms, external datasets, Shih repository code) | Evaluation-only Mathematica use; provenance file; no code copied without a licence check |
| Neural work delays the kernel or η-module | Separate module, read-only use, requests only through the user |

---

## 18. Open questions for the user

1. **Corpus:** which group notebooks can supply G5 inputs (inputs only), and in which areas (amplitudes, QSC, perturbation theory)?
2. **Benchmark machine:** run Mathematica through Wolfbook on the M5 Max, or `wolframscript`? Which Mathematica version is the reference?
3. **Default measure:** is Mathematica `LeafCount` the right "simpler" for your users, or should the default prefer factored denominators and collected numerators (a physics-style form constraint)?
4. **Kernel hook:** should the strategy hook (§14) be proposed to the kernel agent now, so the deterministic `simplify` is designed with it in mind?

---

## 19. References

Identifiers marked † were cited from memory; verify them before external publication.

1. D. Shih (2026), *Learning to Unscramble: Simplifying Symbolic Expressions via Self-Supervised Oracle Trajectories*, arXiv:2603.11164 (from N-1).
2. A. Dersy, M. D. Schwartz, X. Zhang, *Simplifying Polylogarithms with Machine Learning*, arXiv:2206.04115 †.
3. J. Kuipers, A. Plaat, J. Vermaseren, J. van den Herik, *Improving multivariate Horner schemes with Monte Carlo tree search*, Comput. Phys. Commun. (2013), arXiv:1207.7079 † — MCTS for expression optimisation in FORM.
4. D. Silver et al., *A general reinforcement learning algorithm that masters chess, shogi, and Go through self-play*, Science 362 (2018) † — PUCT and expert iteration.
5. G. Lample, F. Charton, *Deep Learning for Symbolic Mathematics*, arXiv:1912.01412 † — sequence models for symbolic tasks; contrast with this plan's ranking-of-exact-actions design.
6. Apple MLX documentation: https://ml-explore.github.io/mlx/ (lazy evaluation, safetensors).
7. Wolfram terms of use: https://www.wolfram.com/legal/terms/wolfram/ (training-data restrictions; N-1 §7.7).
8. WolfSymb V1 §5.6, §7; PLAN-V4 §3.2, §3.11, catalogue 014; `docs_external/semantics.md`.

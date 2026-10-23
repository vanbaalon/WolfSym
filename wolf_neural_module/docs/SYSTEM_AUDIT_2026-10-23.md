---
id: SYS-AUDIT-1
title: "WolfSymb kernel and neural module — implementation audit"
date: 2026-10-23
status: draft
scope: kernel at HEAD 6a7d43d (excluding wolf_neural_module); wolf_neural_module working tree (untracked)
---

# WolfSymb kernel and neural module — implementation audit

> Historical audit at the snapshot above. The module is now committed and
> small models have been trained. See [current status](../reports/STATUS.md)
> and [the campaign receipt](../reports/neural_campaign_checkpoint.json) for
> subsequent fixes, experiments and failed/open gates; the original findings
> below remain an audit record.

**Method.**
- Three independent read-only reviews: kernel code and tests; kernel benchmark evidence; neural module.
- No builds and no full test runs, because the kernel is being developed concurrently.
- Findings marked **[reproduced]** were re-run in a separate session against the current `.venv` build, with the output shown below.
- All other findings cite file and line evidence from the reviews.

## 0. Verdict

**WolfSymb kernel.** It has grown quickly into broad coverage (about 25k lines):

- series, limits and asymptotics;
- quotient and noncommutative algebras;
- ℚ(g) linear solving;
- polylogarithms, MZVs and HPLs;
- η-functions;
- `simplify`;
- codegen.

Breadth now outruns correctness guarantees. Several confirmed bugs return **wrong answers or unsound `False` verdicts**. That breaks the core semantic promise in `docs_external/semantics.md`: never guess; `False` only with a valid witness. The benchmark headline (median 12.6×) is real as recorded but methodologically fragile. The structural performance risk is that every operation converts DAG → FLINT → DAG.

**Neural module.**
- The engineering foundation is solid: exact actions, deterministic searches B0–B4 in Python and C++, a checked and replayable garden, and frozen corpora.
- But **the USP does not exist yet.** There is no encoder, model, training loop or learned search, and `simplify(strategy="neural")` raises `NotImplementedError` (`src/wolfsymb_neural/__init__.py:18`).
- About 5,300 lines and 1.9 GB of local data went into corpus, provenance and partition machinery, against roughly 1,700 lines for actions, search and runtime.
- The roadmap places the first model behind human factory reviews and a 5,000-family gate.
- The module is **not under version control**.

**Fix order.**
1. Make the kernel's verdicts sound.
2. Make benchmarking honest.
3. Unblock the neural network: train first, audit later.
4. Merge the two parallel `simplify` searches.

---

## Part A — WolfSymb kernel

Weaknesses are ranked by impact on the V1 and ETA-1 goals.

### A1. Series and limits ignore branch-cut side → wrong results [reproduced]

```text
series(log(-1 - I*x), x, 0, order=2)  →  I*pi + I*x + x^2/2 + O(x^3)     # true constant for x→0+: -I*pi
series(sqrt(-1 - I*x))                →  I                                 # true: -I
limit(log(I*x - 1), x, 0, 'below')    →  I*pi                              # true: -I*pi; two-sided limit should be Indeterminate
```

**Why it matters.** These are silent wrong answers in the most-used engine. The Mathematica differential generator builds only real-coefficient inputs, so it never exercises this case.

**Fix.**
- In `cpp/series/series.cpp`, when the argument's leading coefficient lies on a cut (log, non-integer powers, sqrt, inverse trigonometric and hyperbolic functions), choose the side from the sign of the first coefficient with a nonzero imaginary part, combined with the approach direction.
- If the side is undecidable, return `Unknown` or raise `IndeterminateBranch`.
- Add complex-coefficient and branch-point differential cases.
- Size: about 150–250 lines plus tests.

### A2. Zero constants that don't look zero are treated as nonzero [reproduced]

```text
c = log(6) - log(2) - log(3)
limit(x/(c + x), x, 0)  →  0            # true: 1
```

**Cause.** `ExprRing::is_zero` (series.cpp ≈110) relies on `together()`, which treats log 2, log 3 and log 6 as independent atoms. ADR-003 deliberately keeps log 6 unsplit. `zeta(2) - pi^2/6` fails the same way.

**Fix.** Add a constant zero test, used before any division or leading-term decision:

1. Evaluate with ball arithmetic. If the ball excludes 0, the constant is nonzero.
2. Otherwise normalize: split logs of rationals into primes, map even zetas to π powers, apply `zeta_reduce`.
3. If still undecided, the result is `Unknown`, never a guess.

Use this one test everywhere: series, limits, `equivalent` and `simplify`.

### A3. `equivalent` returns unsound `False` [reproduced]

```text
p positive:          equivalent(sqrt(p^2), p) → False, witness p = -5     (violates p's assumption)
characteristic 7:    equivalent(y+7, y)       → False, witness y = -5     (it is true in F_7)
```

Also reported: `log(x*y)` against `log x + log y` for positive x and y. The witness search samples integers in [−span, span] and ignores both assumptions and the context's characteristic (`python/wolfsymb/api.py:574-602`). The trust labels `exact`/`none` do not match the PLAN-V4 §3.11 vocabulary.

**Fix.**
- Sample each symbol only within its assumption domain (positive → 1..N, negative → −N..−1, integer, nonzero, …).
- In characteristic p, decide with exact arithmetic mod p and evaluate witnesses mod p.
- Accept a witness only if it satisfies every assumption, and record the domain check in the evidence.
- Align trust names with PLAN-V4.
- Size: small. This is a top priority: the neural module, garden and authored corpora all rely on `equivalent` as their trust anchor.

The earlier `equivalent(x+1, x+2) → Unknown` bug is fixed (c029237) and now correctly returns `False`.

### A4. Assumptions are inert; `simplify` breaks V1 §5.6 and §4

**Assumptions.** They are stored and hashed but read in one place only (`sign_of`, series.cpp:1997). `sqrt(p^2)` and `log(p^2)` stay unsimplified for positive p.

**`simplify`** (`cpp/tools/simplify.cpp`) is a best-first search over rational moves only (expand, together, cancel, factor, apart, collect, merge):
- no assumption-guarded exp/log rules;
- `sin^2 + cos^2` is not reduced;
- it returns a dict, not an `Expr`.

**It is not deterministic.** The budget is 1 s of wall-clock time, so results depend on machine load: the same input gave leaf counts 43, 40 and 38 at 5, 20 and 100 ms. V1 §4 requires identical output on any machine.

**It drops domain cases while claiming `trust="exact"`.** L0 itself already does this: `(x-1)(x+1)/(x-1)` becomes `x+1`. V1 says simplify never drops such cases.

**Fix.**
- Budget in expanded states, not seconds. Keep seconds only as a hard abort, reported as a status.
- Return an `Expr` plus a separate trace and conditions object.
- Record every cancelled denominator as a side condition.
- Add assumption-guarded rule tables (sqrt, log, exp, abs) and the trig rewrite promised in V1 §5.6.

### A5. Reserved head names hijack user functions; application logic leaks into L0 [reproduced]

```text
function("eta", 1)(x)  →  1        # also parse("eta(x)"), from_mathematica("eta[x]")
function("hpl", 2)(x, 1) → -log(1-x)
```

`Context::function` silently forces arity −1 for eta, mzv, hpl, mpl and ncmul. This contradicts semantics §1.5: a conflicting declaration must raise. Head-name string checks appear in 9 files. Include edges also run against the layering: expr→polylog, series↔eta, numeric↔eta, algebra→io.

**Fix.**
- Make these protected `Builtin` heads that raise `DeclarationConflictError` when a user declares the same name.
- Move each head's rules (L0, diff, series, numerics, printing) into a function-traits registry that the domain modules populate.
- Size: medium refactor. It removes the layering inversions and makes the η module a proper client of the kernel.

### A6. No persistent fast representation: everything converts DAG → FLINT → DAG

| Operation | Time |
|---|---|
| 30 multiplications in a `PolynomialRing` | 81 ms |
| `expand((x+y+z+1)^30)`, the same polynomial in one call | 1 ms |
| `diff` on the 135,751-term Fateman result (built in 53 ms) | 0.28 s |
| `substitute` on the same result | 0.17 s |
| idempotent `together` on the same result | 0.11 s |
| re-canonicalising an already canonical η element | 22 ms |
| the η product that produced it | 12 ms |

- `EtaAlgebra` converts Expr → Element → Expr on every call.
- Series coefficients are DAG expressions, re-normalized after every operation.
- V1's `as_poly`/`as_ratfun`/`as_series` and the §5.7 compact term streams do not exist.

**Fix.** Add handle types that own native data and convert to the DAG only on request:
- `Poly` (FLINT `fmpq_mpoly`);
- `RatFun`;
- `Series` with typed coefficient rings;
- `EtaElement`.

Start with `Poly` and `EtaElement`, which matter most for the QSC workloads. This is the largest structural item and decides whether "10× faster than Mathematica" holds on real-size problems.

### A7. Benchmark evidence is fragile [timing asymmetry reproduced]

The recorded median is 12.6× over 40 tasks. It matches the JSON, but:

- **Unequal timing** [reproduced]:
  - WolfSymb gets an untimed warm-up, then the best of three runs (`tests/benchmarks/suite.py:335-341`).
  - Mathematica clears its cache before every timed run (`suite.py:351`).
  - With first-call timings, `jacobian_100`, `groebner_cyclic4` and `factor_mod_101` drop to about 0.6–0.7×.
- **Small tasks:** 10 tasks take under 1 ms in Mathematica, and 20 of 40 take under 1 ms in WolfSymb.
- **No checks or metadata:** outputs are never compared, and no version, machine, thread count or git hash is stored.
- **Stale results:** about 20 commits newer than the recorded WolfSymb run.
- **The median depends on six noncommutative tasks** (10–17,000×) measured against naive hand-written Mathematica rewriting. Without them the median is **10.46×**.
- **The polynomial, linear-algebra and derivative core is mostly 1–5×.** There are two outright losses: `gradient_reverse_200` at 0.7× and `linear_param_30` (the only ℚ(g) system) at 0.9×.
- **Promised workloads are missing:**
  - no task from the group's notebooks (V1 §7);
  - no FORM comparison;
  - no η benchmark;
  - no timing of the Mathematica prototype (ETA-1 §7.3).

**Fix.**
- Use the same cold/warm protocol on both sides, with the median and spread over at least 5 runs.
- Store full metadata and refuse to report results from a stale hash.
- Check every output: compare the results exported from both sides by evaluation at random points.
- Exclude non-identical formulations from the median.
- Use a competent noncommutative baseline (NCAlgebra, FORM).
- Replace sub-millisecond toys with scaled versions.
- Add about 10 tasks taken from real QSC and perturbation-theory notebooks.
- Time the η prototype now.

### A8. Differential and property tests are weaker than they look

- Results JSON is keyed only by `id`, without an input hash or oracle version. Missing cases are skipped silently (`if c["id"] in by_id`).
- CI has no live oracle.
- Series cases use depth-3 inputs at orders 2–4 with real coefficients only, which is why A1 went unnoticed.
- The Hypothesis strategies omit assumptions, logs, Γ, symbolic exponents and characteristic p, which is why A3 went unnoticed.
- **Fix:**
  - Store a hash of the cases and the oracle version with the results, and fail on mismatch or a missing case.
  - Add complex/branch, assumption and characteristic-p generators.
  - Run a nightly live-Mathematica job through Wolfbook.

### A9. Sanitizer and native test coverage is narrow

- The Catch2 suite is 1,270 lines.
- It has no tests for `linear/solve.cpp` (1,401 lines, 40 raw FLINT inits), eta, `mzv/reduce` (threads plus disk cache), gaussian/modular, codegen or `series/fast`.
- The Python suite never runs under ASan or TSan, and `just asan` disables leak detection.
- **Suspected:** about 209 raw `_init`/`_clear` pairs can leak when a deadline exception unwinds, e.g. `fmpq_mpoly_factor_t` in `cpp/poly/gaussian.cpp:~311` while `gcd_gaussian` checks the deadline.
- **Fix:**
  - RAII wrappers for every FLINT type.
  - Catch2 tests for the modules listed above.
  - A nightly ASan build of `_core` running pytest.

### A10. Budgets and interruption are partial

- `Budget.nodes` is ignored, and `terms` applies only to `expand`.
- `series`, `limit`, `diff`, `quotient_ring` and the algebras take no `budget=`.
- Parallel workers receive the deadline but not the `InterruptScope`.
- A new `std::thread` is spawned per call, with no pool.
- A nested `time_limit` exit resets the interrupt epoch, so an interrupt can be lost.
- **Fix:**
  - One budget/cancellation object carried by every public operation.
  - A shared thread pool that propagates the interrupt scope.
  - Restore the outer deadline and interrupt state on exit instead of resetting them.

### A11. Maintainability and packaging

- `series.cpp` (2,290 lines) mixes the engine, special-function rules and limits.
- ℚ(i)(params) arithmetic exists in about five implementations: Num pairs; I-as-a-variable in rational and gaussian; PF in eta; the LEX space in quotient; DAG plus `together` in series and nc.
- The version string is duplicated in `pyproject.toml` and `__init__.py`.
- CI tests Python 3.12 only, while wheels target 3.10–3.13 and development uses 3.14.
- About 25 `build-*` directories sit at the repository root.
- **Fix:**
  - Split `series.cpp` into engine, rules and limits.
  - Converge on the A6 handle types, so there is one ℚ(i)(params) implementation.
  - Single-source the version.
  - A CI matrix for 3.12 and 3.14.
  - Ignore or clean the build directories.

**Checked and sound:**
- An L0 numeric fuzz of 2,954 random expressions against mpmath found no real mismatch.
- The README doctest passes.
- The function reference matches the exports.
- The interning dying-node logic looks correct.

---

## Part B — neural module

### B1. No neural component; the model is gated behind data paperwork [verified]

- Phase D (encoder, `ns-s`, training, learned search) and E (C++ inference) are not started. NS-018 to NS-022 are open.
- The only ML code is a 41-line MLX smoke test.
- The roadmap requires four human-reviewed factories with 100 examples each, plus 5,000 garden families, before Phase D.
- **Fix:** decouple. Train `ns-s` v0 now on an unreviewed, auto-generated garden, and run the ablation on validation data. Keep the review gates for headline claims only. At the measured 284 states/s, about 255k states take roughly 15 min.

### B2. The module is not under version control [verified]

- `git ls-files wolf_neural_module` returns 0 files, yet the parent `CMakeLists.txt:37-41` builds it when `WOLFSYMB_WITH_NEURAL=ON`.
- Provenance is rebuilt by hand as per-file sha256 values inside reports.
- **Fix:** commit the module, with `local/` ignored, so reports can cite commits.

### B3. Effort has gone to duplicated corpus machinery [verified: `local/` = 1.9 GB]

- `benchmark_corpus.py` and `benchmark_corpus_v2.py` are near-copies, with 59 lines differing out of about 340.
- Two more parallel pairs: `benchmark_v1`/`v2`, and `authored`/`authored_extra`, whose families file alone is 1,921 lines.
- About 25 superseded snapshots in `local/`, two gardens of 692 MB each, and stale `build/lib`.
- About 5,850 doc lines in 17 docs, plus 33 JSON reports.
- **Fix:**
  - One registry-driven corpus builder.
  - Archive or delete superseded snapshots.
  - Freeze coverage-v2-r2 as the only benchmark.
  - Cut STATUS.md to a one-page gate table.
  - Move N-1 and NN-EXEC-1 to `docs/archive/`.

### B4. Search is shallow at realistic budgets — the ablation would be meaningless

- **Shallow at 0.1 s:** on 1k–10k-leaf inputs, B2 expands 1–3 states. The median cost ratio is 1.00, and the required form is reached on 2 of 8 inputs. At stratum 1, B2 equals B1 (`coverage_baselines_goal14.json`).
- **About 290 actions** are enumerated for a 62-leaf input.
- **Three hot spots:**
  - a whole-expression exact check of every child, `KernelBridge::equal(initial, child)` (`cpp/neural/runtime.cpp:238,339`);
  - re-factoring every term's denominator on each enumeration (`runtime.cpp:102`);
  - Python endpoint verification, which reserves 25% of the budget; 20 of 120 runs fell back to the identity.
- **Fix:**
  - Check locally with `equal(target_subtree, replacement)`. This is sound because the edit replaces an equal subtree. Keep a full check only on the final result.
  - Cache per-node proposal data (denominator factors, term classes) in the snapshot.
  - Move the endpoint modular check into C++.
  - Make catalogue `v2` (with `merge_terms`) the default (`contracts.py:34` still says `v1` [verified]).
  - Re-measure depth at 0.1, 1 and 10 s.

### B5. The garden produces a weak training signal

- **Too small:** seeds have a median of 49 leaves (max 102), while the benchmark spans 100–10,000.
- **Too shallow:** BFS stops at 64 nodes with `max_candidates=16`. The best node needs depth ≥ 2 in only 23 of 100 families, and 22 families never improve. In effect the labels are greedy one-step targets.
- **No cost-head target:** labels use a constant 0.01 work penalty (`garden/labels.py:40`) and ignore the measured edge seconds.
- **Missing teachers and controls:** no B2/B4/MCTS teacher traces and no inverse-scramble set.
- **Storage:** about 672 MB of SQLite per 100 families, because action JSON is repeated across tables. That is roughly 34 GB at 5,000 families.
- **Fix:**
  - Intern actions with integer IDs.
  - Seeds of 100–1,000 leaves from the 18 train and 6 validation templates.
  - B2-guided expansion instead of BFS.
  - Store per-edge seconds as cost targets, and store teacher traces.

### B6. Corpus equivalence keys are weak

- **Constant collapse:** the key is the digest of `cancel(input)`, so every constant-valued identity falls into one class. In authored-extra, 69 records from 12 families share the zero class.
- **Renaming cap:** renaming keys cover at most 4 symbols; 198 of 500 authored-extra records are unsupported.
- **Authored-500 unusable for training:** 0 records are trainable, given its 12 ancestry groups, 400 conflicting train/validation reservations and 60 records with test ancestry.
- **Fix:**
  - Use structural and construction-ancestry keys for leakage.
  - Exclude constant-valued endpoints from value-key joins.
  - Replace the permutation fingerprint with invariant-signature canonical relabelling (permute only within ties), which scales past 4 symbols.

### B7. No real evaluation against Mathematica

- The only Mathematica comparison is the 20-task v0 smoke suite, run with the old v1 actions.
- "0 G2 losses" used a 30 s B2 budget against millisecond `FullSimplify`, so it is not an equal-time result.
- No `Simplify`/`FullSimplify` runs exist on coverage-v2 or candidate-v3.
- "Cold" in `runner.wl:55` means `ClearSystemCache` in a live kernel.
- **Fix:** after B4, run one process-isolated cold Mathematica pass on the validation set at 0.1, 1 and 10 s, with B2 at equal wall time. This gives the first honest headroom estimate.

### B8. Two parallel `simplify` searches; the bridge is coupled to parent internals [verified]

- The parent now has its own best-first `simplify` with a `SimplifyStrategy{propose, estimate}` hook (`cpp/tools/simplify.hpp:53`). It addresses actions by path; the module addresses them by digest.
- `cpp/neural/kernel_bridge.hpp` uses parent internals: `PowNode::exp`, `AddNode::coeffs`, `MulNode::factors`, `split_coeff`, raw `fmpq_numref`.
- It is validated only against archived parent commits (943decb, f0c4765), not HEAD.
- **Fix:**
  - Converge on one search: the parent's `simplify` with the neural policy plugged into `SimplifyStrategy`.
  - The module keeps its exact actions as a strategy, or moves `merge_terms` and `factor_content` upstream.
  - Ask upstream for a public node-inspection API.
  - Run CI against parent HEAD.

### B9. Python and C++ semantics can drift

| Behaviour | Python | C++ |
|---|---|---|
| Form check | `factor(cancel(e))` (`kernel.py:99`) | `factor(together(e))` plus a structural precheck (`kernel_bridge.hpp:121-141`) |
| `factor_content` sign rule | first non-number term (`kernel.py:115`) | `coeffs[0]` (`kernel_bridge.hpp:112`) |

**Fix:** a single semantics table, plus differential tests comparing Python and C++ on random inputs (trace-identity tests exist only on fixtures).

### B10. Resume is fragile and B3 is weak

- The garden config hashes every `.py` file in the package (`garden/builder.py:69-75`), so editing an unrelated data module blocks resume.
- Reproduction depends on archived `build-*` directories.
- B3 (MCTS) has a uniform prior and a reward equal to the leaf's immediate cost. A duplicate child backs up the parent's reward (`mcts.py:70`).
- **Fix:**
  - Hash only the sources the garden actually imports.
  - Pin reproduction to commits once B2 is fixed.
  - Accept B3 as a weak baseline and say so in reports.

---

## Part C — cross-cutting

1. **Trust chain.** The neural checker, garden labels and authored corpora all use kernel `equivalent` as their anchor. A3 (unsound `False`) and A2 (missed zero constants) therefore propagate into the training data. The module's independent `Fraction` check catches unsound `True` claims, but not a kernel that wrongly rejects. Fix A2 and A3 before scaling the garden.
2. **One simplify.** Kernel A4 (`simplify` semantics) and neural B8 should be resolved together: a deterministic, state-budgeted kernel `simplify` that has domain conditions and a strategy hook, with the neural policy as one strategy.
3. **Honest measurement.** A7 and B7 share one fix: a single cold, process-isolated, output-checked benchmark harness, with metadata, used by both projects.
4. **Version control.** The kernel has history; the module does not. Both need CI against each other's HEAD rather than archived snapshots.

## Part D — recommended order of work

**Kernel, next 1–2 weeks:**
1. A3: assumption- and characteristic-aware witnesses (small).
2. A2: constant zero test (medium).
3. A1: branch-side selection in series and limits, with complex differential cases.
4. A4: deterministic state budgets, an `Expr` return value and domain conditions in `simplify`.
5. A7: a fair, output-checked benchmark harness; re-run on a quiet machine; add notebook tasks and the η prototype baseline.
6. A5: protected builtin heads and a function-traits registry.

Then A6 (`Poly`/`EtaElement` handles), A8–A10 and A11.

**Neural module, next 2–4 weeks (to the first ablation):**
1. Commit the module and archive superseded corpora and docs (B2, B3).
2. Fix search depth: local child checks, cached proposals, C++ endpoint checks, `v2` as default; re-measure (B4).
3. Rebuild the garden for training: integer action IDs, 100–1,000-leaf seeds, B2-guided expansion, cost targets, teacher traces, 5,000 families (B5), after kernel A3.
4. NumPy featurizer and `ns-s`, then MLX behavioural-cloning training (NS-018 to NS-020).
5. Learned best-first over the native session (NS-021).
6. **Ablation gate (NS-022):** learned against B2 and B3 at equal wall time on coverage-v2 validation, three seeds. This decides the USP.
7. Only then: a cold Mathematica comparison, the inverse-scramble ablation, C++ inference, and the migration to the parent `SimplifyStrategy`.

**Stop until the ablation gate is decided:**
- new corpus versions;
- authored or partition audits;
- public-source acquisition;
- D1-real extraction;
- per-increment sanitizer re-certifications;
- new governance documents.

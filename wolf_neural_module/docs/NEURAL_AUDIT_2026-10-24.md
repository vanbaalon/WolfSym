# Neural module audit: implementation and plan (24 October 2026)

This audit reviews `wolf_neural_module` at module checkpoint `c33bc90`, plus
the uncommitted round-2 work in progress, against NS-2 v2.1 and the R0–R5
next-round plan in [SIMPLIFIER_TRAINING_SPRINT.md](SIMPLIFIER_TRAINING_SPRINT.md).

Method:
- It is read-only. Apart from small probes and `tests/test_native.py` and
  `tests/test_checks_and_search.py` (48 passed), nothing was run or edited.
- Paths are relative to the module root.

## Verdict

The engineering is careful:
- every edge gets an exact check;
- traces replay;
- partitions are enforced, and no leakage was found.

The current experiments still cannot show a neural win. The three reasons are
structural, and more data or a larger model will not change them:

1. The learned controller cannot change the search outcome.
2. The baseline B2 spends most of its budget on no-op actions.
3. The evaluation set has no headroom.

Meanwhile the plan adds gates and receipts on top of these problems instead of
removing them.

## Findings, most important first

### 1. The controller cannot change the outcome

- In [cpp/neural/runtime.cpp:280-307](../cpp/neural/runtime.cpp#L280-L307) the
  controller reorders `actions` within one expanded state. The loop then
  executes every sibling anyway.
- The frontier is still ordered by leaf count. The Python reference does the
  same in
  [search/baselines.py:69-135](../src/wolfsymb_neural/search/baselines.py#L69-L135).
- Order matters only when `max_actions` or the wall clock runs out partway
  through the last expansion.
- The controller also stays out on its own:
  - It abstains when the largest predicted benefit is ≤ 0.
  - The default amortized gate consults it only after at least 2 ms of
    algebra, and only while inference stays under 5% of algebra time
    (`runtime.cpp:280-283`). The Python version skips the first 5 ms
    (`learning/controller.py:187`). In 12 of 36 neural runs at 0.1 s it never
    ran (`network_seconds = 0`).
- **Consequence:** the 0 wins / 108 ties / 0 losses against native B2 follow
  from how the search is built; they say nothing about model quality. In 22 of
  the 108 runs the action order differs, yet all 108 final results are
  identical.
- **Fix:** R2 (lazy pending-action scheduling) is the right change. Nothing
  else in the plan should come before it. Until learned scores can defer
  siblings or set frontier priority, more training cannot produce a win.

### 2. B2 wastes most of its budget, so the search is shallow

- **Action count per target:** 4 kernel operations, `factor_content`, up to
  64 merge subsets, 8 numerator/denominator wrappers, and 3 `collect` or 1
  `apart` per symbol (`actions/__init__.py:111-131`, `runtime.cpp:119-154`).
- **Most actions do nothing:**
  - In probes, 68–83% of actions returned their input unchanged, and only 5–7%
    produced a new child.
  - In one case, 285 actions produced 219 unchanged results and 15 distinct
    children.
- **Duplicates are expensive:**
  - They are detected only after the full transform, `replace` and validate
    steps (`baselines.py:80-99`, `runtime.cpp:310-317`).
  - Each one still counts toward `max_actions`.
- **Measured effect:**
  - With `max_actions=256`, B2 expanded **one state**; 241 of the 256 attempts
    were duplicates.
  - It missed a two-step result (`a*(b+c)`).
  - At 2,048 actions, 1,996 attempts were duplicates.
- **Candidate selection is biased:** `max_candidates` keeps the first N nodes
  in reversed post-order. In practice that means the root plus the rightmost
  chain of children (`actions/__init__.py:96-102`, `runtime.cpp:99-103`). The
  headroom budget used 4 candidates and 4 subsets. The oracle graph applies
  the same cut, so the "no headroom" result is partly an artifact of it.
- **Fix:**
  1. Cache "operation × target is a no-op" and skip it without charging the
     budget.
  2. State budgets in distinct children.
  3. Choose candidates by size and recency of change, not by post-order
     position.
  4. Propose merge subsets from syntactic denominator bases. Today every
     term's denominator is factored before any action runs
     (`actions/__init__.py:66`, `runtime.cpp:126`).

  This makes B2 itself much stronger, which helps the product whether or not
  a network is ever used. It also changes what "beat B2" means, so it has to
  happen before any further comparison.

### 3. The evaluation has no headroom

- **Tiny, reused cohort:** there are 12 validation cases from 3 components.
  The pilot, expert, recipes and strong-teacher reports all reuse them.
- **Budgets never bind:**
  - B2 returns the same result at 0.1, 1 and 10 s on every case.
  - On the bridge cases the 512-action cap is reached in 0.02 s.
  - Six of the 12 cases never improve at all.
- **The oracle finds almost nothing:**
  [search_headroom.json](../reports/search_headroom.json) shows the graph
  oracle beating B2 on **1 of 36** cases and **0 of 12** validation cases. The
  reachable graphs have 5–56 nodes, so B2 at these caps is close to
  exhaustive.
- **Exhaustive search adds nothing:** in
  [coverage_baselines.json](../reports/coverage_baselines.json), B4 is no
  better than B2 in any stratum. On the largest stratum every strategy has a
  median cost ratio of 1.0, meaning no improvement at 0.1 s.
- **The headroom that does exist is small:**
  - The strong teacher (train only) finds it on 9/24 inputs at 0.1 s and 6/24
    at 1 s.
  - The gains are typically 6–12% in leaf count, for example 162→153,
    326→288 and 1821→1312.
  - They come mostly from a larger budget or from B3, not from better action
    order.
- **The losses that are real are wall-time losses.** At 0.1 s, `annuity_sums`
  completed zero actions, and `rayleigh_schrodinger`, `buzen_convolution` and
  `reynolds_average` ran out of time without improving. A single kernel call
  can use the whole budget.
- **Consequence:** final leaf count at a budget that never binds is the wrong
  primary metric. The realistic win is less time to reach B2's quality, which
  is the "≥ 3× less median time" branch of NS-2 §11.2. It comes from learning
  which expensive operation to skip or defer.

### 4. The plan's own pivot test has never been run

- NS-2 §11.5: "If after M2 the deterministic B2 already matches `FullSimplify`
  on nearly all of D1 with little headroom, move the main effort earlier to D3
  (relations) or D4 (η / multiple zeta values)."
- The only Mathematica comparison is still the 20-task v0 smoke suite
  ([mathematica_smoke.json](../reports/mathematica_smoke.json)), and it was
  run with the old v1 actions. Nothing has been run on coverage-v2.
- Two things in the parent repo now make this cheap:
  - a cold, process-isolated, output-checked benchmark harness
    (`python -m tests.benchmarks.harness`);
  - a working η-module, which is domain D4.

### 5. Data is about 1,000× short of the plan's own target

NS-2 M2 calls for a reproducible corpus of about 10⁵ states. This is what was
actually admitted for training:

| Source | Admitted for training | Notes |
|---|---|---|
| Strong-teacher controller set | 282 train / 12 validation frames | About 19 train and 3 validation ancestry clusters |
| Search seeds (500 inputs) | 824 train / 460 validation decisions | 128 seeds excluded as protected lineage |
| Authored multi-step (500) | 436 train / 64 validation records | `paper_disjoint=false` |
| Authored-500 | 0 | 400 conflict with existing lineage; 60 have test lineage |
| Authored-extra-500 | 0 | Unassigned |
| Textbook / arXiv | 0 | Evaluation-only; all textbook inputs under 100 leaves |

- **No generator can reach 10⁵:**
  - `data/generators.py` (G1–G3) has 3 fixed shapes with 6 random integers.
  - `data/templates.py` has 30 fixed templates.
  - Reverse scrambling is not implemented: `search_seeds.py:682` hard-codes
    `inverse_scramble_controls: 0`.
- **Authoring by hand is expensive and mostly wasted:** each 500-input
  authored set costs 1–2k lines of bespoke code, and lineage conflicts then
  block most of its output.
- **The partition rules are sound but starve training:**
  - Matching is by exact keys only, plus ancestry union-find.
  - Coarse ancestry aliases send most authored records to "conflict".

### 6. Training and gating problems

- **The gate measures calibration, not ranking.** "Uniform validation CE"
  scores raw outputs as logits divided by 0.05
  (`learning/controller_training.py:15`, `learning/training.py:42`). Any score
  spread larger than about 0.05 makes the model look overconfident. Example:
  the 462k-parameter graph net reaches 0.97 train top-1 accuracy, yet its
  train CE is 4–8 against a uniform 1.78
  ([matched_controls.json](../reports/matched_controls.json)).
- **Early stopping is too noisy to stop on:**
  - Patience 3 on 12 frames (8 informative) stopped the selected controllers
    after 36 updates, selected at step 9.
  - Their validation benefit MSE is about 1.0, roughly what predicting 0
    gives.
  - The standard error of CE over 12 correlated frames from 3 clusters is
    about as large as the gaps being compared (1.77–1.90 against 1.758).
- **The models don't fit the training set, and capacity is not the cause.**
  - On 64 train panels the best tie-aware accuracy is 0.84 (width-32,
    near-best credit).
  - The linear and width-32 models are about equal at roughly 0.55 on the
    pairwise loss.
  - 13.8k parameters should memorise 64 panels × 8 actions. The likely causes
    are optimisation (320 steps, lr 3e-4, init std 0.025) or near-aliasing:
    action features are mean-pooled (`learning/arithmetic.py:124-126`), and
    the alias check tests only exact equality.
- **The inputs leave out B2's main signal.** Neither encoder sees the
  action's result, such as the child's leaf count. The graph encoder sees a
  number only as its sign and log bit-length (`learning/features.py:72-73`),
  so different coefficients can give identical inputs
  ([concept_diagnostics.json](../reports/concept_diagnostics.json)).
- **Most labels carry no signal:**
  - Only 76 of 282 train panels and 8 of 12 validation panels have a benefit
    spread above 0.001; over 70% of panels are ties.
  - Benefit is measured as about 7 B2 states after the first action, so the
    labels describe B2's continuation, not the policy's.
- **The value head is unused.** It exists but plays no part in search.
- **Forking paths:** about 13 controller reports, many ablations and several
  dataset versions were all evaluated on the same 12 validation cases. That
  set has been used for both model selection and the reported gate, so it is
  spent.

### 7. Correctness: sound within the supported fragment, with gaps

**Sound:**
- `validate` restricts inputs to rational functions over ℚ with integer
  powers (`kernel.py:198-222`), so branch cuts cannot arise.
- Every edge gets an exact local equality check.
- Python B2 additionally checks each new state against the input, with kernel
  `equivalent` plus 8 sampled exact rational evaluations (`check.py:47-87`).
- The native endpoint is re-checked in Python.

**Gaps:**
- If the kernel cannot decide an equality, the whole search aborts instead of
  dropping that edge (`runtime.cpp:200-202,341`, `baselines.py:107-108`).
- Domain conditions are only the bases of negative powers in the input and
  output (`kernel.py:225-235`). Nothing flags an output that introduces a new
  condition, and conditions from intermediate states are dropped.
- `factor_content` is implemented twice with different sign rules. Python
  uses the first non-number term (`kernel.py:108-128`); C++ uses `coeffs[0]`
  (`cpp/neural/kernel_bridge.hpp:101-135`). The parity test covers only 3 tiny
  inputs (`tests/test_native.py:14-21`).
- The measure is coarse. A number costs 1, or 3 for a rational, however large
  it is. Strict `<` keeps the input on ties, so `2*(x+1)` and `2x+2` tie.

### 8. Process and code overhead dominates

- **Churn:** since 22 October the module's commits add about 170k lines of
  JSON receipts, 23k lines of Python and 9.5k lines of Markdown.
- **Volume:**
  - 36 one-off campaign, receipt and checkpoint scripts (3.6k lines), of which
    19 hard-code `local/...` paths;
  - about 76 report files;
  - 21 docs (about 6.8k lines). STATUS.md has two overlapping status tables.
- **Duplicated corpus code:** each corpus has its own families, main, worker
  and audit files. The worker files are near-identical. Two generations of the
  benchmark builders run in parallel (`benchmark_v1`/`v2` and
  `benchmark_corpus`/`benchmark_corpus_v2`).
- **Duplicated search code:**
  - There are six search loops: Python B2 and B3, plus C++ B2, B3, BFS graph
    and best-first graph.
  - The parent `simplify` and its `SimplifyStrategy` hook are a seventh.
  - Five convergence contracts remain open in
    [UPSTREAM_REQUESTS.md](UPSTREAM_REQUESTS.md#search-convergence-contract).
- **Hard to review:** some lines are code-golfed, for example
  `runtime.cpp:294`, `search/mcts.py` and `learning/deadline.py`.
- **Resume is fragile:** garden resume hashes every module `.py` file
  (`garden/builder.py:129-131`), so editing any file blocks resuming.
- **The R0–R5 plan adds to the overhead.** Every ticket gets its own configs,
  receipts and gate thresholds. The 23 October audit (B1, B3) already warned
  against this pattern.

## Suggested revised plan

### Step 1. Make B2 honest (1–2 days)

1. Cache no-op operation × target pairs, budget by distinct children, and fix
   candidate selection (finding 2).
2. Re-measure headroom on at least 200 validation inputs. Use uncapped B4,
   larger `max_candidates`/`max_subsets`, and budgets that actually bind
   (`max_actions` of 16, 32 and 64; 0.01–0.1 s).

### Step 2. Run the pivot test (NS-2 §11.5)

1. Run cold Mathematica `Simplify`/`FullSimplify` on coverage-v2 validation
   through the parent harness, with the strengthened B2 at equal wall time.
2. If B2 is already close to `FullSimplify` quality at equal time, move the
   main effort to D3/D4 (relations, η / MZV), where search is deeper. The
   η-module now exists in the parent. Report the D1 result honestly.

### Step 3. Give the learner a lever before training anything

1. Implement R2 lazy scheduling. Run the oracle scheduling control on the
   frozen train headroom cases **first**: if an oracle cannot beat B2, no
   learned policy can.
2. Learn a state value (cost-to-go) and use it as frontier priority. The
   `_frontier_priority` hook already exists. Use bounded-graph
   shortest-distance targets (the R3 horizon labels).
3. Train the cost head on censored log-seconds, and give the time penalty a
   real weight; `0.01 · seconds / remaining` is negligible. The goal is to skip
   or defer expensive `together`/`factor` calls, which is where the real
   losses are (finding 3).
4. Report how often the controller was actually consulted. Test with
   `amortized=False`.

### Step 4. Get data from a generator, not by hand

1. Build a reverse-scramble factory:
   1. sample a compact target from a grammar over the existing family helpers;
   2. apply k random equivalence-preserving kernel actions;
   3. record the verified inverse path as the teacher trace.
2. Aim for 10⁴–10⁵ panels with known paths of 4–12 steps, so that action
   order matters and the labels have spread.
3. Split by generator family plus a structural hash with constants and
   variable names abstracted out. This replaces exact-key ancestry matching
   for synthetic data.
4. Keep the authored, textbook and arXiv corpora as a fixed out-of-distribution
   evaluation set of several hundred inputs, replacing the current 12 frames.

### Step 5. Change the training and the metrics

1. Replace the CE gate with informative-panel ranking regret, aggregated by
   cluster.
2. Train full-batch to convergence: thousands of steps, a higher learning
   rate, and the loss curve plotted. Select on train fit or K-fold over
   components, not on 12 frames.
3. Check near-aliasing by nearest-neighbour feature distance between siblings
   with different labels, not exact equality.
4. Add cheap child or delta features, such as the child's leaf count and node
   delta.
5. Primary metric: actions or time to reach B2's final quality, and the area
   under the anytime curve, at binding budgets.
6. Require at least 30 held clusters before any interval is reported. Confirm
   the first win on held groups that were never used for selection; the
   current 12-case set is spent.

### Step 6. Cut overhead

1. One corpus protocol (`candidates → size → check → audit → export`), with
   one generic worker and a shared family DSL module.
2. One `wsn experiment run <config.json>` in place of the campaign scripts,
   extending the `configs/round2/*.json` pattern.
3. Keep `reports/latest/` plus an append-only `reports/history.jsonl` in place
   of per-campaign receipt files.
4. Make the native loop the only production search and keep Python as the
   test oracle. Converge on the parent's `SimplifyStrategy`.
5. Replace per-ticket gates with one decision log: what was tried, the result,
   and the next step.

### Correctness fixes (small, independent)

- Drop an edge when its equality is undecided, instead of aborting the search.
- Flag outputs whose domain conditions do not follow from the input's.
- Keep a single `factor_content` sign rule, and add randomized Python/C++
  parity fixtures.
- Break measure ties lexicographically on (leaf_count, coefficient bits,
  dag_size).

## Hygiene

- **`local/` is in Dropbox.** It is 4.6 GB with about 35k files, including
  about 22 SQLite gardens and the 295 MB venv. Syncing live SQLite files can
  corrupt them. Move `local/` outside Dropbox, or exclude it with
  `xattr -w com.dropbox.ignored 1`.
- **Absolute paths in tracked files.** 15 tracked reports contain 184 absolute
  `/Users/k0959535/...` paths, and `configs/round2/*.json` has more. Store
  paths relative to the repo root.
- **Superseded snapshots** could be archived or compressed, roughly 2 GB.
  Check each one against
  [archive_2026-10-23.json](../reports/archive_2026-10-23.json) before moving
  it.
  - Candidates:
    - `archive/2026-10-23`;
    - `garden-engineering-v1`;
    - controller v1–v6 directories;
    - `neural-resume` v1–v4;
    - `matched-inverse` v1/v2;
    - the pilot directories;
    - the top-level `.log` files.
  - Keep:
    - `benchmark-coverage-v2-r2`;
    - `garden-larger-v2`;
    - `controller-strong-teacher-v8` and `controller-strong-models-v8`;
    - `search-seed-teacher-current-v2`;
    - `round2-fit-v1`.
- **Tests:** there are about 450, real unit and policy tests that run in about
  16 s. Two gaps:
  - no test covers generator distribution or diversity;
  - no test runs train → eval end to end on a tiny synthetic set.

  A few hard-coded counts, such as 462,517 parameters and `shortage==199`, will
  break on harmless changes.

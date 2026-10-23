> Historical status at baseline commit `e56131e`. See [current status](../STATUS.md).

# Execution status — 23 October 2026

NS-2 **v2.1** governs scope and experimental gates. NS-AUDIT-1 supplies the
roadmap; PG-1 is the subordinate scalar data engine. Native deterministic
search, graph infrastructure and a frozen candidate benchmark are implemented.
**The full A0–F roadmap is incomplete. Three engineering models have been
trained; none has been promoted or shown stronger simplification than B2.**

| Phase | Implemented | Open gates |
|---|---|---|
| Preparation | Governing documents amended; ProofGarden registered; narrow module-doc tracking exception; NB_STATIC rationale corrected | Initial maintainer baseline `5d480f7` exists. Additional validation archives maintainer commit `943decb`. |
| A0 | Optional Python-free static runtime; separate adapter; owning memoization; B0–B2; native/Python dispatch | ON/OFF wheels, identity and fixed-action traces pass. Three isolated cache capacities stay bounded and clear; live native-allocation attribution remains open. |
| A | Typed v2.1 macros, B3 PUCT, B4 bounded enumeration, hard-form goals and replay | Fine-grained orchestration/algebra timing passes the old smoke workload. All six old G2 losses remain eliminated. Larger experiments, complete regression/promotion evidence against the latest moving parent, and comprehensive timeout characterization remain open. |
| B | Coverage revision with all four categories in each partition; 30 templates in 18/6/6; 270 construction checks; full rational/renaming audit; new 2,000 development + 500 frozen test inputs; 240 development baseline observations; original freeze preserved | No new cold-cache Mathematica performance observations. Stored Wolfbook/held notebook adapters and D1-real freeze remain open. No model/generalization or performance claim. |
| C | SQLite/hashed CBOR; deterministic graphs; endpoint/modular checks; resume; graph labels; quarantine; audited exports | Historical engineering fixture only: 100 families, 5,111 states, 141,402 edges. Reviewed factories, inverse-scramble control and 5,000-family/150k–400k-state gates remain open. |
| D | Name-free DAG/action encoder; NumPy/MLX ns-s engineering model; four heads; safe resumable AdamW; three seeded runs; checked opt-in neural action ranking | Engineering pilot only. Full graph supervision, subtree embedding caches, polynomial blocks, catalogue-v2/common-denominator training, value/cost-guided search, admitted data and performance gates remain open. |
| E | No ML framework linked into the runtime | Accelerate inference, bounded safetensors loading and model parity are not implemented. |
| F | Promotion and ablation requirements retained | Expert iteration, frozen ablations, confidence intervals and headline comparisons have not run. |

## First trained simplification model

[neural_pilot.json](../neural_pilot.json) records the first end-to-end engineering
learner, with **462,517 parameters**, Stage A **3 × 64**, Stage B **2 × 128**,
four attention heads and policy/value/operation-cost/stop heads. NumPy is the
inference reference. MLX training uses float32 with reduced-precision matmul
disabled, AdamW `3e-4`, weight decay `0.01`, epsilon `1e-6`, batch size eight,
seeds **0/1/2**, a 24 GiB working-set cap and early stopping after three
unimproved epochs. The runs stop after **4/4/6 epochs**. Use
`local/neural-ns-s-pilot-v4/seed-{0,1,2}/best`; earlier local versions are
development diagnostics.

`local/neural-teacher-pilot-v2` derives **96 train / 32 validation queries**
from the owned coverage-v2 synthetic shards. All **4,096 executed operations**
pass exact kernel equality and independent eight-point endpoint checks;
**195** deterministically sampled modular checks pass. Targets are explicitly
one-step terminal cost plus 0.01 work, with temperature 0.05. Unexecuted or
unresolved actions are masked and timeouts support censored cost loss. No test
shard is opened; older frozen-test lineages are excluded using registry metadata.
Unassigned authored records, public notebooks and private expressions are unused.
Historical cross-registry reservations are unresolved: this small engineering
pilot grants no data admission, independent holdout or production promotion.

All three models beat uniform and train-fitted operation-only predictors on
the pilot labels: validation policy cross-entropy **2.54–2.65**, versus
**3.24** operation-only and **3.47** uniform. NumPy/MLX predictions pass
`atol=1e-5, rtol=1e-4`; all **96/96** compared validation action rankings agree
using the checkpoint's versioned 0.001 grid and action-ID ties. Interrupted
training preserves RNG/sampler state; resumed outputs pass the same tolerance
on all 32 validation examples. GPU updates are not claimed bitwise identical.

Explicit `simplify(strategy='neural', model=...)` ranks the same legal v1
actions inside checked Python B2. Invalid checkpoints, non-finite scores and
unsupported shapes/goals fall back inside the remaining allowance. Resident
policies have bounded owning score caches; model loading is measured separately.
The initial **16 cold / 16 resident equal-time comparisons all tie B2**;
every selected path replays and checks. Median inference share exceeds 25%
on this diagnostic, so **no neural-benefit or overhead gate passes**. The next
work is subtree embedding reuse and multi-step garden supervision, before
model scaling or frozen ablations. Antiderivatives are deferred as requested;
name-free designated-variable features preserve that future direction.

The [verification receipt](../neural_pilot_verification.json) binds the final
report and source checks. Twenty new learning cases cover renaming/subset correspondence, finite
gradients, backend parity, masked labels, bounded checkpoint parsing, optimizer
resume, score ties, owning cache eviction, checked search/fallback, zero budgets
and protected-test exclusion. The module suite passes **333 tests ON** and
**311 tests / 22 skips OFF** against the isolated 0.1.4 wheels. Native sources,
existing corpus bytes and their generation identities are unchanged. This is
not a new native build or validation of concurrent parent edits.

## Current verification

`goal_boundary_checkpoint.json` validates the new isolated **0.1.4** runtime
against archived parent `f0c4765`: **369 passing** combined module/parent Python
tests ON; **347 passing / 22 native-only skips** OFF; **66 native CTest cases**.
The ASan/UBSan and TSan native binaries each pass **69 assertions in five cases**
without name filters or suppressions. ON/OFF wheels each contain one extension,
dynamically link FLINT and link no ML framework. Module source hashes match the
archived native sources. This is archived-parent evidence; concurrent newer
parent work is excluded. The following 0.1.3 reports retain their historical
source/binary hashes and remain the basis for the frozen research environment.

`native_checkpoint.json` binds the checks to archived parent commit
`943decbc8265f60f9d2261986c7f5f3dcd0ebf49`, its recorded module sources and wheel/binary
hashes. Concurrent parent development is excluded from that archive.

- Module: **205 passing** with the ON wheel; **184 passing, 21 native-only skips**
  with the OFF wheel.
- Archived parent: **161 passing** Python regressions in each of ON and OFF.
- Native-only build: **65 passing** CTest cases.
- Native runtime: **36 assertions in four cases** pass under ASan/UBSan and
  TSan, including cache eviction, concurrent sessions, and thread-local nested
  timing/accounting on exceptions. Full binaries run without name filters or
  suppressions. The previously observed Homebrew Catch2 name-filter annotation
  issue is not reported as a clean filtered sanitizer run.
- ON/OFF wheels contain one extension, dynamically link FLINT, and link no
  Python runtime, MLX or Accelerate framework.

`parent_integration_f0.json` additionally checks archived maintainer commit
`f0c4765caa34a4770f3d6ae56cfae68e7949417b`: **368 passing** combined module/parent
tests with native support, **347 passing / 21 skipped** without it, and all
**65** native CTest cases. This includes 163 parent Python regressions in each
mode. Concurrent main-checkout edits are excluded. The newer parent has no new
sanitizer claim; the unchanged runtime's recorded sanitizer checks use 943decb.

The pinned research runtime **0.1.3** exposes `algebra-boundary/1` timing. Kernel time includes
actual transformation, proposal algebra, rebuilding and hard-form predicates;
metadata walks, digests, caches and exact checking remain separate. Nested calls
count once, including failed operations. `apply_call_seconds` is an overlapping
diagnostic, not another term in the elapsed-time partition.

`roadmap_engineering.json` checks all twenty old fixture outputs and selected
traces against Python under fixed action budgets, and replays every selected
path. Fine-grained orchestration is below algebra time on this workload. This is
an engineering timing gate, not cold-cache performance or neural benefit.

Native search reserves 25% of the public wall allowance for independent endpoint
verification and result construction. Verification uses the remaining original
allowance. A timed-out endpoint is discarded in favor of a checked input identity;
search is not restarted and bounded optimality is not claimed. Tiny budgets still
return valid results. Kernel loops use cooperative deadlines; an individual
FLINT call may overrun.

Verification now stops before a finalization margin, and input conditions/identity
metadata are prepared once. `overruns_before.json` and `overruns_after.json`
attribute time on the same twelve development inputs. The matched diagnostic
changes **19/120 late returns to 0/120**, retaining 20 checked identity fallbacks
after the change. This is a measured boundary fix, not better simplification or
a guarantee for arbitrary inputs. `cache_memory.json` separately measures three
cache capacities; RSS high-water figures include transient kernel allocations
and are not live cache-byte attribution.

`stratum_engineering.json` contains **120 checked and replayed observations** on
twelve development inputs, both goals and B0–B4, with a shared 0.1 s allowance.
**99** returned within that allowance; **21** returned late, and **20** used the
identity fallback after verification exhausted its resources/time. Native-call
overruns are relative to the smaller internal search allowance and are reported
separately from full-call overruns. Late outcomes do not justify a performance
claim or a new allowance. These small tables do not evaluate the frozen test set.

## Coverage revision and remaining overruns

`local/benchmark-coverage-v2-r2` is a separate fully regenerated freeze with
**1,500 train, 500 validation and 500 test inputs**, in **840 / 840 / 820** size
strata. All four categories appear in each partition. Every held-out template
and every natural-swell template uses direct construction parameters; eleven
retained train templates disclose their legacy coordinate scaling.

The construction audit passed all **270** template/stratum examples. Full
regeneration took about **493.78 s** with one worker and found **2,405**
equivalence families, with zero cross-partition overlap under exact rational
normalization and every scalar-symbol permutation. **915** inputs also have
exact-checked, independently sampled mathematical references. Natural operators
record their original sources/parameters. Auxiliary Gaussian references retain
recurrence DAGs to stay within verification node bounds. Two timed-out seeds
completed on resume with one worker without changing seeds or selecting easier
replacements. All records were regenerated again before freezing.

`coverage_checkpoint.json` and `coverage_v2_review.json` record this evidence;
[construction definitions](../../docs/BENCHMARK_COVERAGE_V2.md) document ancestry and
operators. This is synthetic-coverage evidence, not neural benefit or a substitute
for Phase C's separate factory review. The original freeze below is unchanged.

`coverage_baselines.json` records **240 checked and replayed observations** on
24 development inputs: both goals and B0–B4 in every train/validation category
and stratum. **231** returned within 0.1 s. The nine late returns all concern
the largest `quadratic_spectral_sum`: four LeafCount calls spend about 0.10 s
in kernel algebra; five required-form calls spend about 2.5 s in the initial
hard-form predicate, which currently normalizes/factors before checking the
search deadline in runtime 0.1.3. That local predicate boundary is addressed by
the isolated runtime 0.1.4 increment below. These are distinct from the repaired endpoint/finalization
overruns. Every overrun remains charged to the original allowance. Late results
are diagnostic only. Baseline jobs retain original timings on resume; fresh
solver sessions share the kernel and OS caches, so these are not cold-cache
performance comparisons. Frozen test inputs are checked for integrity/provenance,
not passed to the baseline solvers.

## Hard-form boundary increment and corpus acquisition

Native runtime **0.1.4** structurally rejects top-level sums containing symbolic
denominators before normalization/factorization. All remaining initial, child
and MCTS reward form checks use cooperative search deadlines. Completed checks
are memoized with owning handles for that search only; exceptions never become
negative cache entries. Budget exhaustion means attainment was not established,
not that the form is mathematically impossible. Individual FLINT calls can
still overrun and every overrun remains charged.

`goal_boundary.json` compares runtimes 0.1.3 and 0.1.4 against the **same archived
f0c4765 parent and Python client**, on the largest selected validation spectral
sum. The five hard-form B0–B4 calls change from **2.50–2.59 s** to approximately
**0.002 / 0.100 / 0.103 / 0.111 / 0.104 s**. All returned identities are checked
and replayed. This attributes the original stall to the initial predicate; it
does not claim strict wall-time guarantees or simplification quality improvement.

`coverage_baselines_goal14.json` repeats the 240 development observations in a
new run directory, preserving the original evidence: **232/240** return within
0.1 s, with all 240 endpoints checked and paths replayed. The eight late calls
are algebra-bound spectral-sum searches, up to about **0.106 s**; no 2.5-second
initial-predicate stall remains. The separate `_concurrent` diagnostic overlapped
regression tests; the main repeat has no other module test/build job scheduled
concurrently. Neither run is a cold-cache performance comparison. The research
venv and frozen data keep their original pinned kernel.

[CA-1](../../docs/CORPUS_ACQUISITION_PLAN.md) now specifies how to gather useful
expressions: owned natural computation intermediates for training, private
D1-real extraction within its authorized root, and a separate public-source
pilot/holdout. Online research prioritizes FUEL rational coefficients,
polybench and rational regression fixtures. `corpus_discovery.json` pins metadata
revisions and request hashes for three repositories; FUEL's coefficient
directory exists, but artifact reuse terms remain unresolved. The source
catalogue records restrictions and pending reviews. Targets are 100 reviewed
public pilot expressions, then 300 separate frozen public holdout expressions,
subject to eligibility and independent-source availability. **Zero public
expressions are admitted or used for training.** This does not close Phase B
or the separate Phase C factory/scale gates.

## Authored-500 engineering staging

`local/authored-500-candidate-v4` contains **500 distinct checked structures**:
50 individually assistant-authored seed problems and 450 explicitly scripted
construction variants. `local/authored-review-50-v4` preserves the first-50
review set. The larger variants differentiate actual product/quotient sources;
they retain source expressions, variables and widths. No zero padding,
coordinate scaling or copied private/public research expressions is used.

Size counts are **100 under-100 controls / 150 at 100–299 / 150 at 300–999 /
100 at 1,000–10,000 leaves**. Every pair passes exact kernel equality and eight
independent domain-respecting Fraction samples, including 50 identity controls.
There are **484 exact rational/renaming keys**, 344 smaller-leaf references and
zero duplicate input structures. References are equivalent representations,
not claims of global optimality or solutions to both goals. Earlier v1/v2/v3
local diagnostics and source snapshots are retained; use v4 for current work.

`authored_500.json` binds source/kernel/Python hashes, record/export hashes,
checks and lineage restrictions. Key-index comparisons find zero exact-key
overlap with either frozen synthetic corpus, without solving their inputs.
Declared ancestry and internal equivalences nevertheless join the 50 proposed
designs into **12 conservative components**. Six seeds have conservative links
to existing frozen test lineages. All records remain **unassigned, engineering
only, with zero training admissions**. Human review, garden overlap audit,
ancestry diversification and split admission remain open. The proposed
300/100/100 authored split has not been made. These records do not replace
existing freezes or Phase C's reviewed factory/scale gates.

The bounded staging builder adds restricted arithmetic parsing that retains
pre-normalization divisor conditions, isolated workers, atomic per-case records,
an append-only attempt ledger, strict resume identities, pending inconclusive
checks and quarantine on disagreement. New tests cover all 50 literal
references, construction provenance/size, domain erasure, syntax rejection,
interrupted resume, corruption/relabeling, quarantine and inconclusive statuses.
Current Python regression counts and reproducible commands are included in
`authored_500.json`; native sources and binaries are unchanged from 0.1.4.

See [the construction notes](../../docs/AUTHORED_500.md) and
[50-seed review sheet](../../docs/AUTHORED_SEED_REVIEW.md).

## Full garden overlap and restricted partitions

`local/garden-overlap-index-v1` now indexes **all 5,111 historical garden states
in 100 families**, with zero unresolved/corrupt entries and no inconsistent
family key classes. It finds **zero exact-key overlap** with the authored set.
Input database/WAL bytes are copied before SQLite opens them; the compact local
snapshot and content-addressed blobs are checked. Resume binds source, code and
kernel identities, rechecks source content and never caches a timeout as a unique
mathematical key. The original garden is not migrated, relabelled or quarantined.
This is current-kernel key indexing: the writer kernel differs, and no new
141,402-edge replay or garden release certification is claimed.

`authored_partitions_v1.json` adds cross-registry ancestry aliases and garden
reservations. It joins the candidates into **nine conservative components**:
**60 records** have existing test ancestry, **400** have conflicting historical
train/validation reservations, and **40 controls** have no external reservation.
The 400 count is a conservative lineage-policy conflict across two frozen
registries and a historical garden, not an assertion of exact expression
overlap, actual model exposure or observed leakage. The earlier twelve-group
count is the less restrictive within-collection audit. All 500 remain unassigned.

Partition proposals must bind the manifest and assign entire components.
Reservations propagate transitively through ancestry, seeds, mathematical keys
and garden families. Test-related and conflicting groups permit regression or
exclusion, never training or an independent new holdout. Incomplete overlap
indexes block all train/validation/test proposals. Saved proposals reconstruct
restrictions from their sources, rejecting edited/re-signed permissions. The
checked all-unassigned proposal reports `release_ready=false`; partition validity
does not grant training admission. The 300/100/100 target remains unmet.

`partition_checkpoint.json` records source/index/manifest hashes, restrictions,
the checked proposal and **454 passing** combined module/archived-parent Python
tests ON; **432 passing / 22 skips** OFF. Eleven new tests cover full-state and
WAL snapshot reading, unchanged inputs, worker-count resume, corrupt/stale caches,
inconsistent families, transitive reservations, incomplete scans and forged
manifest permissions. The 0.1.4 native sources are unchanged; no new native
build/sanitizer claim is made. Earlier authored generation hashes remain valid.

See [the partitioning workflow](../../docs/CORPUS_PARTITIONING.md). Further authored
examples are a separate task; no new expressions were generated by this audit.

## Authored-extra-500 engineering staging

`local/authored-extra-500-v1/export/authored_extra_500.jsonl.gz` adds **500
distinct input structures** across **55 construction families**. The selected
records comprise **27 assistant-authored literals and 473 procedural instances**.
Size counts are **100 under-100 controls / 150 at 100–299 / 150 at 300–999 /
100 at 1,000–10,000 leaves**. Stored checks report exact kernel equality and
eight independent domain-respecting Fraction evaluations for all 500 pairs;
412 references have fewer leaves and 12 inputs normalize to their references.
No new 500-pair mathematical regeneration is claimed by the integration check.

The [collection audit](../authored_extra_500.json) reports **390 exact rational
keys**, including **69 records with exact-key overlap** with the earlier
authored collection. Its **26 components** merge declared construction ancestry;
they do not yet include all mathematical-key and cross-collection reservation
links required for partition admission. Renaming keys exist for **299 records**;
**198** exceed the four-symbol support bound and **three** remain unresolved
after resource limits. Observed comparisons find no matching stored keys in
either frozen synthetic corpus or the historical gardens, including all 5,111
states of the validated garden index. Incomplete key coverage and declared
kinships prevent an independence claim.

All records remain **unassigned, engineering only, with zero training
admissions**. Human review, unresolved overlap handling and integration with the
whole-component partition policy remain open. The existing partition manifest,
frozen benchmarks and garden data are unchanged. The combined staged count of
1,000 authored inputs is not a count of independent mathematical families.

The [integration receipt](../authored_extra_integration.json) checks source/kernel
identity, both export hashes, all 500 stored row checksums, export/slot agreement
and the audit's counts. It also revalidates the full garden index and reproduces
its stored-key comparisons. **96 authored tests pass** in the pinned research
environment; **107 authored/partition tests pass** with the isolated 0.1.4 ON
wheel. The supplied test file contributes 22 cases. No generation sources,
collection bytes, native sources or existing freezes were changed; no commits
were created.

## Original frozen candidate benchmark

`local/benchmark-candidate-v3` contains **1,500 train, 500 validation, 500 test**
inputs. Stratum counts are **840 / 840 / 820** for 100–299 / 300–999 /
1,000–10,000 leaves. All 2,500 representations regenerated before freeze;
**2,420** equivalence families have zero cross-partition overlap under exact
rational canonicalization and all scalar-symbol renamings. Whole declared
construction kinships share partitions. The historical draft assignment has
16 detected violations and remains restricted to engineering use.

Scaling uses recorded polynomial coordinate substitutions. It introduces no
zero padding or copied research expressions and does not establish independent
natural-swell coverage. The candidate registry's conservative grouping exposes
held-out category gaps; **the Phase B gate remains open**. Frozen inputs are
immutable choices for this candidate, not evidence that its coverage is adequate.

`benchmark_checkpoint.json` records counts, source/dependency/Python/kernel
hashes and full regeneration. `template_isolation.json` records the small-seed
registry comparison. Timeouts retry the same seed; bounded jobs preserve a
transaction per admitted task. Worker-count/resume, corruption, relabeling,
single-writer exclusion and freeze immutability have tests. Earlier candidate
snapshots v1/v2 predate the final provenance/timeout contract; use v3.

## Other local data

The historical garden fixture remains in `local/garden-engineering-v1`, bound
to the archived kernel/source hashes in `garden_engineering.json`. Its full
141,402-edge replay and seed regeneration passed in that recorded environment.
All admitted endpoints passed independent Fraction checks; 7,181 selected
modular checks passed. This is not a current 5,000-family data release or a
production certificate. Earlier action-contract `/2` graphs are obsolete;
current content extraction is restricted to numeric and symbol-monomial content
under `rational-macros/2.1`.

Authorized metadata inventory found 17,626 text/notebook candidates, skipped
10,118 `.mx` files and 25 symlinks, and read no notebook contents. A bounded
30-second pure-text scan examined 655 files, admitted zero eligible inputs,
and reported one parser crash, one timeout and a 200-expression shortage. This
was not an exhaustive scan. Parsing now runs in isolated bounded subprocesses.
Research contents, rejection provenance and expressions stay local and
evaluation-only. No extracted expression has been used for training.

## Reproduction

From the parent directory, using the recorded ON wheel in `local/venv`:

```sh
wolf_neural_module/local/venv/bin/python -m pytest -q wolf_neural_module/tests
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/verify_native.py
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/roadmap_smoke.py
wolf_neural_module/local/venv/bin/wsn bench verify-corpus wolf_neural_module/local/benchmark-candidate-v3
wolf_neural_module/local/venv/bin/wsn bench audit-corpus wolf_neural_module/local/benchmark-candidate-v3 --seconds 300
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/stratum_smoke.py
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/benchmark_checkpoint.py
```

Reproduce the separate 0.1.4 boundary/integration checks without replacing the
frozen-corpus kernel:

```sh
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/verify_goal_boundary.py
PYTHONPATH=build-neural-wheel-inspect/goal14-on:wolf_neural_module/src \
  wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/goal_boundary_smoke.py
```

These commands expect the archived `build-neural-goal14baseline`, its ON/OFF
wheels and native/sanitizer builds. To make another coverage timing repeat, use
`coverage_baselines.py --run-directory <new-local-directory> --report <new-report>`
with that isolated ON wheel on `PYTHONPATH`; preserve earlier timings.

`verify_native.py` expects the archived ON/OFF wheels and native build directories
under `build-neural-943baseline` / `build-neural-wheels/943-{on,off}`. Mathematical
corpus re-audit requires its pinned source/Python/kernel; integrity verification
is separate. Subsequent phases cannot close failed baseline or data gates.
No commits were created by this implementation increment.

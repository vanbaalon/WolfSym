# Upstream integration ledger (NS-007)

Current increment, 24 October 2026: runtime 0.1.6 is checked against fixed parent
snapshot `e56131e`, with 573 parent Python tests in each ON/OFF mode, 343 module
tests ON and 319/24 skips OFF. See the
[campaign receipt](../reports/neural_campaign_checkpoint.json). The older
wheel/build evidence below remains historical; current CMake extension checks
do not establish new wheel-packaging or moving-HEAD integration gates.

Updated 23 October 2026. This is a local ledger; nothing was sent externally.
The parent baseline exists at `5d480f72348aa778926783462fedf16eb5c9d059`.
The current ON/OFF validation additionally archives maintainer commit
`943decbc8265f60f9d2261986c7f5f3dcd0ebf49`; both modes pass its 161 Python
regressions. Concurrent changes in the main checkout are outside that snapshot.
The newer archived `f0c4765` parent also passes the ON/OFF no-model integration:
163 parent regressions per mode and 65 native CTest cases, with the current
module's 205 tests passing ON (184 passing / 21 skipped OFF). See
`reports/parent_integration_f0.json` for commands and wheel/source hashes.

| Contract | State | Module use |
|---|---|---|
| Optional native CMake hook, OFF by default | Landed in d39e02f | Static runtime; separate nanobind source compiled into the existing extension |
| Public statistics, polynomial information, structural digest and modular evaluation | Landed in 02c0f88 | Capability-checked facade; legacy raw-CBOR IDs preserved |
| factor_terms, merge_terms, collect, apart, fraction and predicates | Landed in 02c0f88 | Versioned v2 action catalogue and hard-form goal |
| Cooperative deadlines | Landed in 02c0f88 | Monotonic search limits; scoped operation deadlines; FLINT calls may still overrun |
| Parent simplify strategy hook | Landed in 5d480f7; module adapter pending | Two search implementations still coexist; convergence contract below |
| Native inference / Accelerate | Module Phase E pending | No ML framework dependency added to the kernel |

Remaining requests/evidence:

- A research text caused a parser subprocess to exit with SIGSEGV; its format
  and support status still need diagnosis.
  Static extraction now isolates parsing with CPU/wall limits and records local
  rejection provenance. A minimal non-private reproducer and upstream parser
  hardening remain to be established; no research expression is copied here.
- Hard interruption of a single long FLINT call is still unavailable. Reports
  must retain overruns rather than restart a solver allowance.
- Domain conditions lost during upstream L0 construction cannot be recovered
  by the module. Production domain-policy agreement remains open.

`NB_STATIC` does not by itself prohibit inter-extension type sharing: compatible
nanobind extensions share their registry by default. The integrated binding
choice preserves one kernel/interner and avoids duplicate mathematical state.
See NS-AUDIT-1 §8.2 for the corrected rationale.

## Search convergence contract

The [24 October executable probe](../reports/search_integration_contract.json)
now reproduces the occurrence, wrapper, zero-budget, empty-proposer and result
metadata gaps below against a staged native extension. Fixed parent snapshot
`04c1f1d` passes 726 parent tests / one skip with neural ON and OFF, with binary
import assertions. This closes the no-model regression check for that snapshot;
it does not make the strategy contracts interchangeable. No parent interfaces
were changed to force the adapter through these mismatches.

The intended production direction is one parent search, with the module
providing features, checkpoint inference and a strategy. The current
`SimplifyStrategy::propose` / `estimate` hooks are a starting point; simply
connecting the learner would change the research contract in several places:

- Parent actions address one occurrence by path and use `replace_at`.
  Module actions bind a structural target and replace all equal occurrences.
  A single macro must retain that meaning and its one-action cost/depth;
  translating it into several path edits would change the experiment.
- The typed v2 catalogue carries numerator/denominator **transformation**
  wrappers and coefficient operations. Parent `Action`/`apply_action` does
  not currently express all of those operations. Raw numerator extraction is
  not a value-preserving substitute for the wrapper.
- Parent options bound states and proposal count, but do not expose all
  module action/depth/growth bounds, required-form goals, preserved domain
  conditions or completeness/optimality statuses. The adapter must preserve
  these distinctions, including stale-action rejection and checked replay.
- An empty custom proposal list currently selects the parent's default
  catalogue. Research needs to distinguish an empty catalogue from an absent
  custom proposer, especially for unsupported states and bounded exhaustion.

First agree those narrow interfaces and add a module-owned adapter through
`kernel_bridge.hpp`. Then run differential fixtures with repeated targets,
subset operations, preserved domains, zero/tiny budgets, temporary growth
and fixed action counts. Preserve B3/B4 and Python reference fixtures as
research controls. Retire the duplicate production B2 loop only after the
adapter passes these checks and no-model parent regressions; do not silently
change the existing traces or call either search consolidated before then.

This section records the remaining integration work. No parent source changes
or external requests were made as part of this ledger update.

## Polynomial Horner action: measured follow-up

The [round-two loss diagnosis](../reports/latest/round2.json) includes a bounded,
evaluation-only Horner probe. It improves 46/47 existing endpoints and reaches
the imported reference's kernel leaf count on 25. This is evidence for adding
the transformation, not a neural win or an optimum/reachability claim.

The narrow operation is `horner(v)` on expressions polynomial in `v`,
with rational-function coefficients in the other symbols. Preserve sparse
exponent gaps, rational coefficients, context and domain guards; exclude
negative powers of `v` and non-polynomial dependence. Bound coefficient
extraction, expansion, degree and output size. Build through kernel operations,
add the Python reference before the bridge/native implementation, and require
exact local checks, independent endpoint checks and selected-path replay.

Version the expanded action catalogue and its feature/checkpoint contracts;
do not append an operation to the existing model's fixed ten-operation head.
Keep existing traces replayable and refuse incompatible checkpoints explicitly.
The local probe includes multi-variable and subtree choices; these are bounded
oracle proposals, not an implementation of this live action or a training set.

**Module implementation:** runtime 0.2.6 now supplies the Python reference and
kernel-bridge implementation under opt-in catalogue v3. It bounds structural
degree by `max_power`, expansion by `max_terms`, and validates output resources.
Failed operations are not cached; successful Horner entries and proposal
eligibility retain degree/expansion limit distinctions. No parent API was added.
Python/native fixed-action traces and replay pass. The matched 200-case
catalogue comparison gives 69 wins / 131 ties / zero losses at one second,
with two verification regressions at 0.1 seconds. Existing encoders explicitly
refuse v3; the eleven-operation feature/checkpoint and training work remains open.


## Round-three implementation follow-through

Runtime 0.3.0 versions v3 arithmetic features/checkpoints and supplies native
conditional-head inference. It retains v2 compatibility and refuses diagnostic
fitting checkpoints. Successful independent incumbents survive later resource
limits within the original allowance; output domains include intermediate guards.
V3 denominator guards require an exact implication argument, rather than merely
unioning a stricter condition onto the result. Source-level L0 domain loss
remains an upstream limitation. Randomized content-sign fixtures now agree.

The parent gains opt-in checked-executor, acceptance, enumeration-completeness
and deterministic tie-key hooks, explicit empty-proposer semantics and optional
action/depth/growth/zero-time limits. Existing defaults are preserved. Generic
custom executors report `executor_asserted` trust; the module adapter separately
proves each local transformation and independently checks returned endpoints.
The adapter lives entirely behind `kernel_bridge.hpp` and owns no second kernel.

`Session.parent_search` / `search(..., engine="parent")` run deterministic B2
through the parent loop. Fixed-action fixtures agree with the module reference
for all three catalogues, repeated targets and typed wrappers. The qualified
snapshot is parent `04c1f1d` plus the integration patch, with ON/OFF Python and
native regressions. This does not qualify concurrently changing parent HEAD.

The learned pending frontier still uses the module research loop. Consolidating
that scheduler, its timing/statistics and incumbent notifications into the
parent remains necessary before retiring the duplicate production path.
B3/B4 and Python references remain experimental controls. No promotion follows
from the adapter or from these small validation experiments alone.

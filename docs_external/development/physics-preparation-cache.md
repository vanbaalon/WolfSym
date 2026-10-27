# Numerical preparation and cache reuse

27 October 2026. Implements the first priority of the
[Stage 9 optimization review](physics-stage9-optimization-review.md).
The public numerical APIs, algorithms, stopping tolerances and trust levels remain
unchanged. This is preparation reuse, not an optimizer-result cache.

## What changed

`NumericFunction` formerly cleared its entire 64-entry program dictionary when
full. A 100- or 300-output gradient therefore evicted its own programs while
being evaluated. Each `find_minimum` also rebuilt the objective/gradient/Hessian
evaluators even when the symbolic derivative cache hit.

Programs now use a shared **thread-local weighted LRU**: 16 MiB of accounted
storage, at most 4096 entries. Individual least-recent entries are evicted;
an oversized entry bypasses admission. Prepared derivative bundles have a separate
8 MiB accounted budget and 32-entry ceiling. A warm bundle lookup uses its source
objective, so it does not rehash the complete dense Hessian on every solve.

Keys include expressions, variable ordering, native contexts, arithmetic backend,
precision/context identity and scoped assumption fingerprints. MP keys retain
context objects, not recyclable IDs. The existing bounded thread-local MP contexts
are reused; a precision change creates a distinct numerical key. Programs with
unsupported heads still fall back to Arb. Function domains and cooperative abort
are checked on warm evaluations as well as new builds. Failed/cancelled builds
are not admitted.

Each solve still constructs its initial values, bounds, scales, constraint scales,
iteration counters, solver workspace and stability report independently. Multistart
reuses preparation but computes each trajectory/candidate afresh. Cached numerical
constants and derivative layouts are read-only during execution. A shared
`NumericFunction` uses separate numerical caches in different threads.

The budgets account for code, expression-node references, constants and layouts.
They are **not a strict heap/RSS bound**: native expression storage, Python
allocator overhead, the existing symbolic derivative cache and solver workspaces
are outside those budgets. Cache overflow preserves results but may reintroduce
compilation cost. Dense Hessians are still dense; sparse/banded specialization is
the next work item, not a feature delivered by this change.

## Validation

The selected numerical, optimizer, assumptions, abort, bridge and differential-system
suite passes **293 tests**.
Sixteen focused cache tests cover 63/64/65/100/300 outputs, repeated and changed
objectives/starts, variable ordering, native contexts, 15/50/70 digits, MP context
mutation, scoped assumptions, complex branches, domains, Arb fallback, real LRU
eviction, oversize bypass, failed builds, cooperative cancellation, changed
bounds/scales/constraints and concurrent thread isolation. Existing tests retain
nonlinear constraints, Lagrangian curvature, weak active cones and zero modes.

Both reference pages and their runnable examples were regenerated. No public cache
configuration API or additional numerical certification is introduced.

## Fresh measurements

The same benchmark script ran against parent `e37bc72` and this implementation,
using the **same frozen native extension** (hash in the saved records). Each case
clears preparation/program and symbolic derivative caches for its first call;
library imports are warmed first. Seven subsequent public calls give the median.
A compilation spy runs separately, outside the timer. Both versions validate the
same exact minima, stationarity and feasibility; all repeated implementation calls
compile **zero** new programs.

Mathematica 15.0.1 was evaluated through Wolfbook on the existing kernel, with
fresh authored `FindMinimum` fixtures. Seven warm public calls use the Stage 9
accuracy/precision goals. Every Mathematica result passes its independent checks.
WolfSymb includes KKT and full curvature checks in its timed call; Mathematica's
additional validation is outside its timer. The machine was not reserved, so
near-parity differences are not strong evidence of a win. No downloaded notebook
was evaluated, and no GPU/WolfNum backend was used.

| Case | Before ms | After ms | Before/after | Mathematica ms | Mathematica/after |
|---|---:|---:|---:|---:|---:|
| quadratic20 | 1.771 | 0.275 | 6.45× | 0.266 | 0.97× |
| quadratic63 | 6.006 | 0.949 | 6.33× | 0.759 | 0.80× |
| quadratic64 | 6.168 | 0.953 | 6.47× | 0.893 | 0.94× |
| quadratic65 | 9.111 | 1.041 | 8.75× | 0.980 | 0.94× |
| quadratic100 | 16.075 | 1.965 | 8.18× | 1.551 | 0.79× |
| quadratic300 | 82.305 | 12.540 | 6.56× | 13.701 | 1.09× |
| chain100 | 25.468 | 2.040 | 12.49× | 3.945 | 1.93× |
| chain300 | 124.666 | 13.148 | 9.48× | 30.850 | 2.35× |
| vacuum15 | 0.900 | 0.472 | 1.91× | 4.591 | 9.72× |
| vacuum50 | 2.826 | 1.846 | 1.53× | 4.437 | 2.40× |
| cancellation70 | 0.376 | 0.136 | 2.76× | 0.086 | 0.63× |

The 100–300-variable quadratic/chain cases improve by **6.6–12.5×**. Warm
compilations drop from 201/601 (100/300 outputs) to zero. The cache-threshold
cliff disappears. Repeated vacuum solves improve at machine and 50-digit precision;
the 70-digit cancellation case also improves, but still trails Mathematica.

Mathematica remains faster on several diagonal fixtures, while the coupled chains
and vacuum fixtures favor WolfSymb. No across-the-board advantage is claimed.
The fresh rerun of all nine original Stage 9 fixtures also passes; its separate
result file retains exact-constraint and physical-slice checks.

First-call costs and memory must not be confused with warm improvements:

| Case | Before first call ms | After first call ms |
|---|---:|---:|
| quadratic20 | 4.137 | 4.222 |
| quadratic63 | 9.084 | 8.998 |
| quadratic64 | 9.162 | 9.086 |
| quadratic65 | 14.252 | 9.411 |
| quadratic100 | 23.449 | 17.457 |
| quadratic300 | 148.518 | 116.401 |
| chain100 | 33.620 | 23.379 |
| chain300 | 204.121 | 143.409 |
| vacuum15 | 1.469 | 1.667 |
| vacuum50 | 2.977 | 3.279 |
| cancellation70 | 0.561 | 1.074 |

Some first calls are slower because bundle construction/accounting costs are paid
before reuse. These are not fresh-process startup timings. Peak RSS in each JSON
is the cumulative macOS process high-water mark, not an isolated per-case memory
measurement. Accounted cache storage is reported separately for each case.

## Reproduction and remaining work

```sh
python tests/benchmarks/physics_preparation_cache.py --output /tmp/preparation-after.json
python tests/benchmarks/physics_preparation_cache.py --stage9 --output /tmp/preparation-stage9.json
python -m pytest tests/unit/test_numeric_preparation_cache.py tests/unit/test_constraints_optimize.py -q
```

Run the same script with the parent package on `PYTHONPATH` to reproduce the
before record. `physics_preparation_cache.wb` / `.wl` contains the authored fresh
Mathematica reference. Raw records, all seven timing samples, compilation counts,
precision/error checks, memory counters and the comparison table are in
`tests/benchmarks/physics_preparation_cache_*.json`. The earlier monkeypatch probe
is historical and requires its pre-change code tree; it is not the production
implementation or the source of these new speedup claims.

Next: preserve diagonal/banded Hessians and avoid unnecessary dense tangent-space
products, then benchmark 100/300/1000 variables with near-flat modes and active
constraints. Those changes must retain the existing stability qualifications.
See [credits](numerical-methods-credits.md).

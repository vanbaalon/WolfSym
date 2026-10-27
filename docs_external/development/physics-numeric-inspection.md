# Bounded reuse of numerical graph inspection

27 October 2026. Baseline `c626006`. The general dense controls showed a remaining
preparation bottleneck: the same objective graph was inspected for validation,
walked again for cache accounting, then walked again before compilation. This unit
reuses structural inspection for large graphs. It does not change differentiation,
numerical arithmetic, the compiler, solver algorithms or full curvature checks.

## Implementation and memory policy

`NumericFunction` already traverses expression graphs to determine holomorphy.
It now optionally retains that complete child-before-parent order, its ordered
roots and argument-edge count as immutable tuples. Scalar/vector compilation may
reuse it only when the requested roots match. Precision/context and assumption
keys still control numerical program construction; constants are converted anew
for the selected arithmetic context. No point values or answers enter inspection.

Retention requires at least **4,096 unique nodes**, no more than **250,000 edges**,
at most **4,096 outputs**, and at most **2 MiB of accounted metadata per function**.
Small and oversized graphs retain the previous transient inspection behavior.
These are conservative limits, not a universally optimal crossover. They keep the
extra storage focused on the large general dense cases that benefited in the
probes. Vector compilation still independently enforces its stricter 20,000-node
limit and all its other existing limits; retention cannot bypass those limits.

Prepared-bundle accounting can seed its traversal with the objective's inspected
order and edge count, then visit only additional derivative nodes. Seeded traversal
preserves graph topology and includes seeded nodes/edges in limit checks. The
retained objective/gradient/dynamic-Hessian inspection is explicitly included in
the existing **8 MiB prepared-cache budget**; the program budget remains **16 MiB**.
Public NumericFunction objects own their bounded inspection directly, outside
those LRUs. These bounds are accounted-storage estimates, not a process/RSS cap.

The estimate is `256 + 64*node_count + 8*root_count` bytes per retained inspection,
including Python node-wrapper/reference allowance. On `fullDense200`, inspection
retains 20,735 nodes and 79,308 argument edges. The prepared bundle increases from
2,876,120 to **4,203,424 accounted bytes**, still below its budget. On the smaller
shared objective in `dense600`, retention is skipped and preparation remains at
6,337,432 bytes. Oversized bundles still bypass admission; no cache is enlarged.

## Balanced retention audit

The first separate-process runs showed substantial timing variation, including
warm paths with no inspection work. They are archived rather than discarded. A
balanced ABBA audit alternates policy enabled/disabled, clearing both caches for
each cold solve and timing seven warm solves afterward. Four cold and 28 warm
samples per mode are retained per case. Both modes use the new code; disabled
retention is an isolation experiment, not a literal parent-version comparison.

The default size gate is active. Thus the `retained` mode in the artifact means
policy enabled, not necessarily a retained graph: the dense300/dense600 and
quartic controls below retain none in either mode. Their differences illustrate
measurement variability. Times are milliseconds; rows report medians.

| Case | Policy off cold | Policy on cold | Policy off warm | Policy on warm |
|---|---:|---:|---:|---:|
| dense300 | 155.453 | 159.240 | 3.597 | 3.547 |
| fullDense100 | 74.165 | 66.312 | 1.039 | 1.032 |
| dense600 | 594.586 | 609.881 | 12.132 | 12.377 |
| fullDense200 | 304.439 | 273.812 | 2.974 | 2.977 |
| quartic40 | 12.358 | 12.879 | 5.335 | 5.293 |

The general dense 100/200-variable cases improve by about **11%/10% on cold calls**
in this balanced audit. Warm timings are essentially unchanged. Earlier alternating
probes also favored general dense retention, but with varying magnitudes; those raw
samples are retained. The result supports a targeted large-graph optimization,
not a universal speedup. The 4,096-node gate avoids retaining small inspections
without a demonstrated benefit.

## Profile evidence and rejected experiment

On the general dense 200-variable case, the parent diagnostic profile records
0.418 s and 1,152,445 calls; the final profile records 0.316 s and 737,711 calls.
Shared graph-walk time falls from **147 ms across four calls to 62 ms across three**;
the accounting walk now reuses the saved objective prefix. Native gradient time
is 55/56 ms, and compilation is 98/94 ms. These are overlapping cumulative profile
times, not quantities to sum or substitute for unprofiled public timings.

A separate prototype compiled long sums using `reduce(operator.add)` to preserve
left-to-right summation. It was rejected: on the 20,000-input synthetic case,
compilation was 88 ms for the existing chain versus 94 ms for the fold, and each
evaluation was 234 versus 487 microseconds. The full size sweep, source and raw
samples are archived. The production compiler is unchanged; neither arithmetic
reassociation nor compensated Python `sum` is introduced.

## Public before/after and Mathematica

The same native binary and eleven authored cases are used in separate parent and
implementation Python processes. Imports and objective construction are excluded.
The first call clears Python preparation/derivative caches; native arenas remain
warm. Warm results are medians of seven fresh solves. All timings are milliseconds.

Mathematica uses fresh symbols, goals 8, and separate point/value/gradient checks.
WolfSymb includes KKT and the complete curvature spectrum inside the solve;
FindMinimum does not produce that report. These are public workflow comparisons,
not identical low-level operations. No downloaded notebooks are evaluated.

| Case | Before first | After first | Before warm | After warm | Mathematica first | Mathematica warm |
|---|---:|---:|---:|---:|---:|---:|
| diagonal1000 | 105.103 | 110.119 | 4.854 | 5.462 | 250.028 | 241.721 |
| chain300 | 37.460 | 38.888 | 2.207 | 2.358 | 32.413 | 32.319 |
| band2300 | 40.865 | 47.510 | 2.451 | 2.765 | 42.132 | 41.692 |
| dense20 | 2.637 | 2.476 | 0.130 | 0.196 | 0.758 | 0.325 |
| dense100 | 18.755 | 23.652 | 0.675 | 0.707 | 2.239 | 1.960 |
| dense300 | 148.677 | 171.648 | 3.452 | 3.492 | 19.759 | 19.633 |
| dense400 | 257.412 | 296.498 | 5.565 | 5.766 | 49.421 | 53.070 |
| fullDense100 | 70.814 | 67.923 | 0.957 | 1.089 | 45.979 | 46.390 |
| dense600 | 556.321 | 637.780 | 11.867 | 12.200 | 120.902 | 127.958 |
| fullDense200 | 296.300 | 260.030 | 2.736 | 3.015 | 182.571 | 194.400 |
| quartic40 | 11.897 | 12.534 | 4.940 | 5.432 | 1.202 | 0.697 |

This single-pass table is noisy, including cases that do not retain inspection.
It must not be used to claim improvements on the unchanged controls or general
performance parity. The final general dense 200-variable first call is 260 ms,
versus 296 ms in the parent run and 183 ms in Mathematica. The balanced audit above
provides the stronger evidence for the retention decision. Dense first calls and
the nonlinear quartic remain slower than Mathematica. Repeated quadratic solves
remain faster in these fixtures, with full curvature included on the WolfSymb side.

## Validation and remaining work

**358 selected regression tests pass.** Twelve new cases exercise scalar/vector
reuse after eviction, 15/50/80-digit contexts, scoped assumptions, per-function
byte/edge limits, the default size gate, vector compiler limits, seeded traversal,
full metadata accounting, Arb/domain/callback/native-context behavior and aborts.
The existing complex, threaded, constrained, dynamic-Hessian, sparse/banded,
nonlinear and high-precision tests remain green.

All eleven public benchmark cases validate; full spectra match the parent within
`rtol=atol=1e-11`, and all warm compilation counts are zero. Legacy 63/64/65-variable,
vacuum 15/50-digit and cancellation 70-digit cases also pass with zero warm
compilations. Mathematica verifies every case without messages through Wolfbook.

Compilation is now a larger fraction of general dense first-call cost. The tested
fold alternative should not be adopted. A next experiment could lower directly
from the native coefficient/factor representation, or select a native evaluator
for a sufficiently large workload. Such a change requires its own cold/warm
crossover and complex/precision/domain tests; no new native or GPU path is added.

## Artifacts and credits

`tests/benchmarks/physics_numeric_inspection*` retains the public harness and
before/after data, balanced audit, earlier prototype/alternating data, rejected
fold experiment, profile snapshots, precision/cache checks, saved `.wb`, `.wl`
and Mathematica JSON. Profiles reuse `physics_preparation_traversal_profile.py`.
Native hashes and raw samples distinguish observed results from proposals.

This is original integration of standard immutable-DAG reuse. It uses the existing
Python compiler and existing numerical libraries, with no copied external code or
new algorithm/dependency. Credits continue in
[numerical-methods-credits.md](numerical-methods-credits.md). The earlier sparse
coloring, HVP, Enzyme and GPU literature remains research context, not an implemented
backend or the source of the measured reuse gain.

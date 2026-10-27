# Bounded native machine arithmetic

27 October 2026. Baseline `8706761`. The previous profile found Python source
compilation still consuming about 94 ms on a general dense 200-variable objective.
This follow-up replaces that compilation for sufficiently large supported scalar
machine expressions with a bounded C++ instruction interpreter. It preserves the
existing ordered expression graph and its already rounded machine constants.

## Implementation and contracts

The interpreter supports real inputs, finite real constants, ordered addition and
multiplication, and constant integer powers with absolute exponent at most 1024.
It accepts **256–32,768 instructions**, at most **250,000 operand entries** and at
most **250,000 inputs**. The constructor independently validates dimensions,
opcodes, backward references, constants and powers. Its flattened operand storage
and instruction capacity are included in the existing **16 MiB program-cache
budget**. This is accounted retained storage, not a process/RSS limit; temporary
construction and per-call scratch are separate. Oversized entries bypass caching.

Arithmetic folds preserve left-to-right order. There is no reassociation, fused
multiply-add transformation, compensated summation, runtime compiler subprocess,
GPU backend or new dependency. Native evaluation releases the GIL and uses local
scratch so concurrent calls share no point-dependent state. Native construction
and evaluation check cancellation, including periodic checks during long programs.

Complex points and nonfinite intermediate results retry the existing Python
program in a separately accounted cache entry, retaining its domain/overflow
behavior. Noninteger powers, function calls, complex constants, arbitrary
precision, small/oversized programs and older extensions without the binding use
the existing portable route. Shared vector programs retain their existing
implementation and bounds. Exact differentiation, Hessian layouts, solver choices,
precision and assumption keys, full KKT checks and all curvature eigenvalues are
unchanged. No answers, derivative values or factors are cached by this change.

## Crossover audit

The archived ABBA audit alternates forced native and portable scalar programs on
the same binary/code. Four cold and 28 warm samples per mode are retained. Both
modes check the known minimum and full spectrum. Representative median timings
are milliseconds:

| Variables | Instructions | Portable cold | Native cold | Portable warm | Native warm |
|---:|---:|---:|---:|---:|---:|
| 8 | 78 | 1.473 | 1.225 | 0.103 | 0.101 |
| 16 | 206 | 3.719 | 3.123 | 0.160 | 0.153 |
| 24 | 391 | 5.086 | 3.964 | 0.164 | 0.142 |
| 40 | 965 | 12.444 | 9.145 | 0.297 | 0.239 |
| 64 | 2304 | 30.009 | 22.853 | 0.525 | 0.412 |
| 100 | 5386 | 59.592 | 40.509 | 0.955 | 0.677 |
| 200 | 20735 | 252.480 | 173.516 | 2.965 | 1.853 |

At 100/200 variables, cold calls improve by **32%/31%** and warm calls by
**29%/37%**. The default 256-instruction gate conservatively excludes the smallest
cases with marginal warm gains. The first tested clearly beneficial size is 391
instructions; 256 is a policy between tested points, not a measured universal
optimum. Expression structure and platform affect the crossover.

## Public comparison with Mathematica

Separate parent and implementation Python processes use the **same rebuilt native
binary**. Parent Python never invokes the new binding. Imports and objective
construction are excluded. First calls clear Python derivative/preparation caches;
native arenas remain warm. Warm timings are medians of seven fresh solves.

Mathematica 15.0.1 runs the authored cases with fresh symbols in an existing
Wolfbook kernel, goals 8, and independent value/point/gradient checks. WolfSymb
includes KKT and complete curvature reporting inside its timer; Mathematica's
FindMinimum timer does not include a full curvature report. These are public
workflow comparisons, not identical low-level operations. No downloaded notebook
is evaluated. All timings below are milliseconds.

| Case | Before first | After first | Before warm | After warm | Mathematica first | Mathematica warm |
|---|---:|---:|---:|---:|---:|---:|
| diagonal1000 | 91.491 | 78.366 | 4.866 | 4.589 | 239.002 | 227.883 |
| chain300 | 34.369 | 27.320 | 2.130 | 2.081 | 29.031 | 27.430 |
| band2300 | 39.775 | 32.706 | 2.392 | 2.345 | 39.241 | 39.270 |
| dense20 | 2.057 | 2.121 | 0.136 | 0.136 | 0.626 | 0.333 |
| dense100 | 19.285 | 17.704 | 0.674 | 0.667 | 2.145 | 1.867 |
| dense300 | 143.095 | 140.236 | 3.441 | 3.406 | 17.722 | 18.686 |
| dense400 | 251.350 | 246.286 | 5.619 | 5.499 | 44.588 | 46.141 |
| fullDense100 | 60.040 | 42.068 | 0.949 | 0.734 | 43.075 | 42.350 |
| dense600 | 544.471 | 562.259 | 11.683 | 12.086 | 118.944 | 114.429 |
| fullDense200 | 231.337 | 177.961 | 2.856 | 1.757 | 189.186 | 200.029 |
| quartic40 | 12.117 | 12.714 | 5.006 | 5.361 | 1.288 | 0.663 |

All eleven cases verify. Parent/new full curvature spectra match exactly in the
saved results, and warm calls trigger no Python recompilation. General dense
100/200 first calls narrowly beat Mathematica in this run; the balanced native vs
portable audit provides stronger evidence for the optimization itself. Shared
600-variable first calls still cost about 562 ms versus Mathematica's 119 ms.
The nonlinear control remains slower. The small changes in dense600 and quartic40
are not evidence of gains; the balanced study targets the general dense cases.
Warm solves include fresh solver and curvature work, not cached answers.

## Profile check

On fullDense200, diagnostic cProfile totals fall from 295 to 237 ms. The parent
spends 87.5 ms in `_compile_program` (including 68.6 ms in Python compilation);
the native route instead spends 12.5 ms constructing its instruction arrays and
program. Native gradient time is 50.8/59.9 ms and graph-walk time 58.9/62.3 ms.
Those remaining costs motivate further preparation work. Profile cumulative
values overlap and must not be summed or substituted for unprofiled timings.
The before/after profile JSON and reusable profiling harness are archived.

## Validation and reproduction

The selected numerical, precision, cancellation, assumptions, bridge and optimizer
regression suite passes **386 tests**, including 28 native-program tests. The
eleven legacy cache/precision fixtures also verify with zero warm compilations. Coverage
includes malformed native layouts, instruction/operand bounds, ordered rounding,
signed zero, negative integer powers, exceptional intermediate fallback, complex
points, arbitrary precision, missing native bindings, bounded cache admission,
concurrent evaluation and cancellation without partial cache publication.

Build the extension from this revision before running the native tests. From a
configured Python environment, run:

```sh
python tests/benchmarks/physics_machine_program.py --output /tmp/machine-after.json
python tests/benchmarks/physics_machine_program_crossover.py --output /tmp/machine-crossover.json
python -m pytest -q tests/unit/test_machine_program.py
```

The crossover script deliberately forces both routes and records raw samples.
The parent artifact uses the parent Python package with the same rebuilt native
extension; merely disabling the threshold in new Python is a separate isolation
audit. The authored `.wl` and saved `.wb` record the Mathematica run. Source,
raw before/after measurements, full spectra, crossover samples and native hashes
are under `tests/benchmarks/physics_machine_program*`.

## Credits and next work

This is original integration of a conventional ordered instruction interpreter,
using existing nanobind bindings, C++ standard-library arithmetic, CPython's
portable evaluator and FLINT/Arb expression/constant infrastructure. NumPy/SciPy
continue to supply numerical linear algebra; Wolfram Research supplies the
comparison system. See [numerical-methods credits](numerical-methods-credits.md).
No external algorithm implementation was copied. The modern sparse coloring,
compiler AD, HVP and GPU methods in the [literature review](physics-derivative-literature-2026-10-27.md)
remain proposals; this change is not an implementation of those papers.

The next target is shared dense first-use preparation, where replacing objective
compilation has little effect. Profile derivative/layout work before changing it.
For genuinely sparse nonbanded Hessians, exact structural coloring remains a
separate experiment requiring full residual/curvature validation. Extending the
interpreter to transcendental functions should follow separate domain and
rounding tests plus a measured crossover; unsupported heads currently retain the
established evaluator.

# Shared numerical programs for vector outputs

**Implemented follow-up:** [native Hessian preparation](physics-hessian-preparation.md) reuses dependency-selected reverse-gradient rows and shared graph inspection. The measurements and review status below describe their original commits.

**Next-work review:** [recent derivative algorithms and existing native capabilities](physics-derivative-literature-2026-10-27.md). This follow-up changes documentation and priorities, not the measurements below.

27 October 2026. Follow-up to [compact Hessians](physics-structured-hessian.md),
using parent commit `708ef23` and the same frozen native extension in both trees.

## What changed

NumericFunction previously compiled each scalar output independently. In a dense
300-variable quadratic gradient, the separate programs could not coexist in the
16 MiB program cache. Each solve recompiled 601 scalar programs; the 400-variable
case recompiled 801. Single-entry LRU eviction was correct, but cyclic scans through
an oversized working set had no reuse.

Expression vectors now traverse one shared DAG and compile a single function with
multiple outputs. Identical nodes are computed once per point; duplicate outputs
retain their positions. The existing scalar instruction lowering is shared by both
paths. No algebraic reassociation, partial-sum rewriting, precision reduction or
point-value caching is introduced. Traversal is iterative and checks cooperative
abort while preparing a large graph. The generated source contains trusted opcode
indices, not user expression text.

The same change benefits optimizer gradients and dynamic Hessian vectors, numerical
ODE right-hand sides and other symbolic NumericFunction vectors. Symbolic Jacobian
entries still use their existing scalar evaluation path. Callbacks and native
CompiledFunction handling are unchanged. Both machine and multiprecision contexts
are supported. This is CPU Python bytecode generation, not a native/GPU backend.

The shared program uses the existing thread-local weighted LRU. Its key includes
the ordered output expressions, variable order, native contexts, numerical context
and precision, and scoped assumptions. Domain, input/output precision, finiteness
and cancellation checks remain in force. Failed builds are never admitted.

Preparation is capped at **4,096 outputs, 20,000 unique nodes and 250,000 argument
edges**. These are conservative implementation bounds, not measured optimal
crossovers. Unsupported heads or exceeding a bound selects the scalar/Arb path.
A generated program exceeding the existing byte budget is discarded. A small
negative cache entry remembers the fallback when it fits and survives eviction.
This bounds shared code generation; it does not make the old scalar fallback,
temporary allocations or process RSS subject to a hard memory limit. Very large
vectors can still encounter scalar cache churn. Chunked vector programs and
admission changes remain future work.

## Measurements

The same new harness runs against both Python trees in separate processes, using
the same native binary. Imports are warmed before clearing numerical/derivative
caches. It records a cold first call and seven warm public calls, each independently
checked outside the timer. A separate warm call counts compilations; optional
profiling also runs outside the timers. Cache counters include those untimed calls.
Every solve still returns and checks its full curvature spectrum. All spectra
match the parent within `rtol=atol=1e-11`; all warm compilation counts after the
change are zero.

The solve objectives are the previously documented authored diagonal, chain,
second-neighbour and dense positive-definite quadratics, with minimizer all ones.
Shared vector cases use 1,000 outputs `(i+1)*s+s*s`, where
`s=sin(x+y)+cos(x-y)`, at `(0,0)`, with exact integer expected results. The independent
case uses `sin(x_i)+x_i^2` at the zero vector. These fixtures distinguish shared and
mostly unshared work; nonlinear nonzero/complex points are covered by unit tests.

Fresh Mathematica FindMinimum calls use accuracy/precision goals 8. Independent
point and gradient checks run outside Mathematica's timer, while WolfSymb includes
its KKT/full-curvature report in the timed solve. Mathematica vector cases use
`N[expressions /. rules]`, not Compile; they include substitution and simplification
and are not matched machine-code kernel tests. In particular, the exact zero
points simplify their transcendental expressions. These are public workflow costs,
not universal speed claims. All ten Mathematica results verified successfully on
the existing Wolfbook kernel, without running downloaded notebook code.

| Case | Before ms | After ms | Speedup | Mathematica ms |
|---|---:|---:|---:|---:|
| diagonal1000 | 6.210 | 4.682 | 1.33× | 234.605 |
| chain300 | 2.608 | 2.152 | 1.21× | 29.658 |
| band2300 | 2.888 | 2.500 | 1.16× | 39.926 |
| dense20 | 0.221 | 0.176 | 1.26× | 0.320 |
| dense100 | 1.569 | 1.053 | 1.49× | 2.063 |
| dense300 | 1324.277 | 5.778 | 229.20× | 19.843 |
| dense400 | 2492.918 | 9.314 | 267.66× | 47.533 |
| shared1000d15 | 2.596 | 1.524 | 1.70× | 2.623 |
| shared1000d50 | 6.199 | 3.749 | 1.65× | 2.546 |
| independent1000 | 2.787 | 2.001 | 1.39× | 59.635 |

Dense 300/400 warm solves improve by about **229×/268×** over the parent, and
are **3.4×/5.1× faster than the fresh Mathematica workflow measurements**. The
50-digit shared vector remains slower than Mathematica (about 3.75 vs 2.55 ms).
Structured solve gains are smaller because their cache working sets already fit.

The dense 300 objective plus joint gradient now occupy about 3.29 MB of accounted
program storage in two cache entries, with no evictions. Dense 400 occupies about
5.66 MB in two entries. The budgets remain estimates; native DAG storage, Python
allocation overhead and solver arrays are not a strict total-memory bound. Raw
JSON includes cumulative macOS process peak RSS, which is not per-case allocation.

Cold dense preparation remains expensive: about **3.77 s at 300 variables** and
**8.90 s at 400**, down from 4.94/10.74 s. The large warm speedup does not apply to
an isolated first solve. The next priority is shared symbolic derivative/Hessian
preparation, with separate measurements for differentiation, lowering and code
compilation. Wider vector programs will also need bounded chunking instead of
falling back wholesale. No cache-size increase or accuracy relaxation was used.

## Validation, documentation and artifacts

**316 selected regression tests pass**, including 12 new vector-program cases.
The new tests cover scalar/vector agreement at 15/50/80 digits, duplicate/output
order, complex branches, a counted shared special-function call, a 300-output
dense gradient, domain/nonfinite rejection, Arb fallback, each preparation bound,
oversized admission, failed compilation, warm cancellation, assumptions, precision
changes, native contexts and concurrent use of a shared function object. Existing
optimization tests cover independent stationarity/full curvature, constraints,
scales, near-zero modes and multiprecision; numerical root/ODE/quadrature and cache
regressions also pass. The older cache-boundary tests now require one shared
compilation rather than one per output, while retaining independent value checks.

The legacy cache-boundary 63/64/65, vacuum 15/50-digit and cancellation 70-digit
benchmark cases pass separately, all with zero warm compilation. Their original
historical result files remain unchanged. The numeric_function/find_minimum
reference pages, runnable examples and help records were regenerated.

Artifacts under `tests/benchmarks/`:

- `physics_vector_programs.py`: fresh public-call harness; `--output` selects the
  result file, `--profile` additionally profiles the dense 300 warm solve.
- `physics_vector_programs.wl` and `.wb`: authored Mathematica source and saved
  evaluated notebook, using the existing kernel.
- `physics_vector_programs_before.json`, `_after.json`, `_comparison.json`,
  `_mathematica.json`: raw samples, compilation/cache counts, complete solve
  spectra and derived ratios.
- `physics_vector_programs_legacy_cases.json`: fresh prior benchmark cases.

Recorded runtime: Python 3.14.6, NumPy 2.5.4, SciPy 1.18.1; macOS-26.6.2-arm64-arm-64bit-Mach-O. Mathematica: 15.0.1 for Mac OS X ARM (64-bit) (July 2, 2026).

See [method credits](numerical-methods-credits.md#shared-numerical-vector-programs) for the CasADi architectural reference and attribution of the actual Python, mpmath, Arb and Wolfram components.

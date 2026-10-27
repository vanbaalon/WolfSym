# Physics Stage 5 — numerical contracts, local roots and interpolation

Implemented 2026-10-27 against `b8ff95b`. PW-05.1, PW-05.3–5 and the numerical feasibility part of PW-05.2 are implemented. Packaging integration is a recorded handoff; the all-cases-faster performance target remains open.

This is the baseline implementation report. Subsequent native interpolation,
ITP/Taylor roots and mixed-precision/sparse system paths are documented in the
[acceleration follow-up](physics-numerical-acceleration.md), with
[algorithm and software credits](numerical-methods-credits.md). Timings and backend
descriptions below describe the baseline, not the accelerated implementation.

## Public behavior

`NumericValue` / `NumericArray` are explicit approximate data, separate from exact `Expr` and certified `Ball`. Input precision, working digits, residual/step tolerances, error estimates and certification are distinct. Machine data cannot be promoted to 50 digits by changing an option. Root outputs retain `accuracy_digits=None`, `certified=False`; a tiny residual alone is not a forward-error bound. The returned decimal point is reevaluated before reporting convergence, so rounding cannot silently defeat a requested tolerance.

| Operation | Supported contract | Boundary |
|---|---|---|
| `approx`, `numeric_array` | Real/complex points, rectangular arrays, explicit machine conversion, Ball midpoint/radius adaptation | No second symbolic arithmetic system; unknown errors stay unknown |
| `numeric_function` | Exact expressions, compiled machine functions, callbacks and interpolants; shapes/domains; composition; symbolic/supplied Jacobians | Arbitrary callbacks must compute with the supplied `ctx`; no automatic interval extension |
| `NumericFunction.enclose` | Existing Arb certified point evaluation of an exact expression at exact inputs | Callback/compiled enclosures rejected; no interval propagation through uncertain input |
| `find_root` | Real sign brackets; damped Newton for square systems; complex holomorphic Jacobian or real/imaginary split | Local estimates only; continuity assumed for a bracket; singularity, stagnation and budget failures explicit |
| `interpolation` | One-dimensional piecewise linear data, cubic Hermite with supplied first derivatives, vector/complex outputs, derivatives 0–3 | No default cubic slope estimation, multidimensional interpolation or automatic interpolation-error bound |
| WS / Mathematica | `findRoot`, reports, `bracketRoot`, callable interpolants, bounded `FindRoot` / `Interpolation` conversion, W-functions | Unsupported options are rejected; bare function-object serialization and partially numeric symbolic substitutions are unsupported |

`expr /. FindRoot[...]` works when the rules make the expression fully numeric, including the source notebook's `T /. FindRoot[...]` idiom. The result is a NumericValue/Array, not an exactified decimal. Python workflows pass `result.root` to a `NumericFunction`. Source-error and interpolation-error metadata are separate and are not propagated as certified bounds.

The [numerical workflow guide](../reference/guide-numeric-workflows.md) and seven generated reference pages contain runnable Python/WS examples. Full option and derivative conventions are on [find_root](../reference/find_root.md), [numeric_function](../reference/numeric_function.md), and [interpolation](../reference/interpolation.md).

## Algorithms and implementation choices

Machine brackets call [SciPy Brent](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.brentq.html), then independently test the returned residual. The multiprecision path safeguards Newton steps inside a real sign bracket and otherwise bisects. Systems use a damped Newton iteration with explicit residual decrease, singular/ill-conditioned Jacobian diagnostics and separate residual/step stopping tests. Analytic derivatives are preferred; two centered-difference step sizes provide an explicitly uncertified derivative discrepancy estimate. Every such probe counts against the evaluation budget.

The exact expression DAG is lowered once to a straight-line numerical program. Only trusted opcodes, integer slot numbers and captured callables enter generated Python code; arbitrary expression text is never executed. Opaque declared heads do not alias similarly named backend functions. Unsupported native heads use Arb point evaluation. Program/context caches are bounded, partitioned by precision/context, and contain no solved-root or evaluated-answer cache.

Scalar solves avoid matrix allocation. A 2x2 system uses partial pivoting and an explicit infinity-norm condition estimate. Larger machine systems use NumPy; larger multiprecision systems use [mpmath LU and condition estimates](https://www.mpmath.org/doc/current/matrices.html). Internal contexts are thread-local; externally supplied callbacks receive private contexts. The existing `time_limit` and abort scopes are checked between evaluations; a single running Python callback cannot be preempted by those checks.

Interpolation prepares interval coefficients once per context and uses binary search plus Horner evaluation. Interior-knot derivatives use the right interval, except at the last knot. Extrapolation defaults to an error; optional polynomial extension is explicit. The [Mathematica derivative-data convention](https://reference.wolfram.com/language/tutorial/NumericalOperationsOnData.html) is adapted from `{{{x}, y, dy}, ...}` to native Hermite data; ordinary sampled data require explicit order 1. Mathematica's default cubic inference is not silently replaced by a linear interpolant.

## Physics acceptance and backend feasibility

The read-only source is `2509.18273/Kruskal_coord.nb`, selected cell 1, SHA-256 `5c746150c91c62aaaedb0cc84ce7ac89a059275a94cfa2794fb6c5207bb47e52`. Its extracted source and converter warnings are frozen in [physics_stage5_sources.json](../../tests/benchmarks/physics_stage5_sources.json). The downloaded notebook was never evaluated.

Its `numT` inverts

`r(T;k,s) = Gamma(2/3)/sqrt(pi) * (3k/s)^(1/3) * 1F1(-1/6;1/2;-s^2 T^2)`.

The authored reduction sets `k=s=1`, `r=2`, selects the positive branch in `[0,10]`, and independently checks the root at 110-digit arithmetic. It gives `T = 2.7329802722874664862986650856993956789789689218498835504395014153019036216017111...`. This validates the inversion ingredient; it does not reproduce the whole tortoise-coordinate integration or plot. The timing case starts Newton at 3 in both systems; a separate test exercises the sign bracket.

The stage-7 feasibility prototype is one backward Euler step of

`u'=-1000u+v^2`, `v'=-v`, `(u0,v0)=(1,1)`, `h=1/10`.

The residual system is `{101u-1-v^2/10, 11v/10-1}`. Its exact step is `v=10/11`, `u=(1+v^2/10)/101`; the 50-digit result agrees within `1e-49`. Pivoted 2x2 and general 3x3 systems are also checked at 15/50/80 digits. This establishes a usable multiple-precision implicit linear/nonlinear solve dependency, not an adaptive ODE solver or global integration-error control.

Tested backends: Python 3.14.6, NumPy 2.5.4, SciPy 1.18.1, mpmath 1.3.0 and existing FLINT/Arb 3.6.0. SciPy used its installed platform wheel; no native WolfSymb build changes were needed. NumPy/SciPy/mpmath have permissive BSD licenses, with additional bundled-library notices in NumPy/SciPy; their installed metadata is the licensing inventory. Existing FLINT licensing/build remains unchanged. No GPU path is used for these small local systems or multiprecision scalars.

**Packaging handoff:** until the packaging owner adds a `numerics` extra, install `numpy scipy mpmath` explicitly. Proposed extra: `numpy>=1.24`, `scipy>=1.10`, `mpmath>=1.3`. Stage 5 imports its numerical backends only when needed and raises typed missing-backend errors. A package-wide exact-only install is already blocked by eager imports in `limits_c6.py` (mpmath) and `viz/hypergeometric.py` (NumPy); these pre-existing imports need a packaging/core follow-up. `pyproject.toml` and CI were left to their recorded owner.

## Validation

- **179 selected regression tests pass** on an isolated snapshot of the committed base plus only Stage 5 changes. This includes 27 Stage 5 tests and the converter, bridge, objects, script, codegen and Stage 4 suites.
- **27 frozen Mathematica comparisons pass** at machine, 50 and 80 digits, with independent high-precision residual checks for all root cases. Interpolation values/derivatives are checked against Mathematica; separate tests verify cubic reproduction, vector/complex shapes, domain/extrapolation and precision preservation.
- Failure tests cover singular/ill-conditioned and multiple-root systems, poles inside sign brackets, evaluation/iteration/time budgets, nonholomorphic splitting, callback precision violations, compiled adapters, opaque heads and rounding below requested output accuracy.
- All seven new reference pages execute successfully; every new script alias and documented option has an example. A broader documentation run still encounters **three pre-existing test failures**: the `latex(..., page_width=None)` example is ahead of its committed API, the Stieltjes page lacks a WS example, and six older option examples are missing (`elliptic_theta.q`, `function_expand.assumptions`, `gegenbauer_c.x`, `harmonic_number.r`, `matrix_dot.compact`, `simplify.assumptions`). These were confirmed in HEAD, not introduced by Stage 5.

Reproduce with `python -m pytest` on the selected files above, `python tests/benchmarks/physics_stage5.py --verify-only`, and the source-page reference generator. The authored [Wolfbook notebook](../../tests/benchmarks/physics_stage5.wb) runs [physics_stage5.wl](../../tests/benchmarks/physics_stage5.wl) on the existing kernel; [Python driver](../../tests/benchmarks/physics_stage5.py), [Mathematica references](../../tests/benchmarks/physics_stage5_mathematica.json) and [timing/results JSON](../../tests/benchmarks/physics_stage5_results.json) are frozen alongside it.

## Performance

Mathematica 15.0.1 and WolfSymb run equal working-digit and `digits-3` target settings, with 7 batches of 10 public calls. Prepared functions/interpolants are outside timing; the JSON separately records construction-inclusive root times. Interpolation loops through 100 varying points per batch to avoid constant-call folding. Imports, display and external serialization are excluded; WolfSymb's NumericValue construction and final rounded-point residual check are included. Different algorithms/stopping rules remain explicit, and every compared result passes the independent accuracy gate. This was a shared, concurrently active host; near-parity ratios are not robust rankings.

The first profiling pass exposed context cloning, interpreted DAG dispatch and general tiny-matrix solves. Thread-local internal contexts, straight-line DAG lowering and specialized pivoted tiny solves removed those costs. In exploratory runs, the prepared 50-digit coupled solve fell from about 2.43 ms to 0.31 ms, and the stiff step from about 2.31 ms to 0.17 ms; the final path additionally checks the serialized root's residual.

**11/18 root comparisons have lower observed medians.** The horizon ingredient is faster at all three precisions. Multiprecision brackets and interpolation remain slower, as do several near-parity root cases. This stage does **not** meet an all-cases-faster claim. Next performance work should move the multiprecision iteration/interpolation hot loops behind a native batch interface, retaining the same precision/error tests.

| Case | Digits | WolfSymb µs | Mathematica µs | Mathematica / WolfSymb |
|---|---:|---:|---:|---:|
| cos-newton | 15 | 28.8 | 63.4 | 2.20x |
| cos-newton | 50 | 219.8 | 273.4 | 1.24x |
| cos-newton | 80 | 258.4 | 184.6 | 0.71x |
| cos-bracket | 15 | 34.5 | 26.7 | 0.77x |
| cos-bracket | 50 | 231.9 | 43.4 | 0.19x |
| cos-bracket | 80 | 271.4 | 47.1 | 0.17x |
| complex-root | 15 | 36.9 | 62.7 | 1.70x |
| complex-root | 50 | 339.0 | 366.6 | 1.08x |
| complex-root | 80 | 394.3 | 385.5 | 0.98x |
| coupled-system | 15 | 48.1 | 60.1 | 1.25x |
| coupled-system | 50 | 308.8 | 342.9 | 1.11x |
| coupled-system | 80 | 380.7 | 401.5 | 1.05x |
| horizon | 15 | 404.1 | 519.5 | 1.29x |
| horizon | 50 | 1022.0 | 2407.8 | 2.36x |
| horizon | 80 | 1247.9 | 3006.1 | 2.41x |
| stiff-step | 15 | 32.3 | 61.4 | 1.90x |
| stiff-step | 50 | 172.5 | 161.8 | 0.94x |
| stiff-step | 80 | 187.1 | 153.3 | 0.82x |
| linear | 15 | 2.7 | 0.6 | 0.21x |
| linear | 50 | 12.6 | 1.1 | 0.09x |
| linear | 80 | 13.3 | 1.1 | 0.08x |
| hermite | 15 | 2.7 | 0.6 | 0.23x |
| hermite | 50 | 13.7 | 2.1 | 0.15x |
| hermite | 80 | 14.4 | 2.2 | 0.15x |
| hermite-derivative | 15 | 2.7 | 1.9 | 0.71x |
| hermite-derivative | 50 | 13.2 | 3.3 | 0.25x |
| hermite-derivative | 80 | 14.0 | 3.4 | 0.25x |

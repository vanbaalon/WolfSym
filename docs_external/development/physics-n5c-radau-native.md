# N5c: native multiprecision Radau linear algebra

28 October 2026. Frozen parent: `c12d0b64a68de98be0734e802ca7710b255fd3ec`.
This packet moves iteration-matrix assembly, factorization, repeated corrections
and linear residual evaluation from Python into C++/FLINT. It implements the
native-linear-algebra part of N5c; transformed stages and Jacobian graph blocks
remain future work. The public solver interface and automatic method selection
are unchanged.

## Why this boundary

A diagnostic profile of a 68-row, 60-digit stage system spent about 1.35 of 1.44
profiled seconds in mpmath LU (94%). Profiling adds overhead; that ratio identifies
the bottleneck rather than predicting a speedup. Moving only the LU would leave
Python constructing and multiplying every dense iteration matrix. The delivered
boundary also removes those operations from the normal native path.

`bindings/numeric_lu.hpp` owns an original matrix and its pivoted LU factors. The
Python cache keeps at most four factors, keyed by precision, stages, step size and
immutable Jacobian entries. It stores fallback source arguments without retaining
the engine through a reference cycle. A factor can outlive its engine and is
released normally when its last owner goes away.

For frozen and stage-dependent Jacobians, native assembly reproduces the portable
operation order: round `h*A`, round its product with the Jacobian entry, then round
identity minus that product, all at the original context precision. Tests compare
every represented matrix entry, including diagonal and coupled layouts, at
30/50/100/200 digits. Assembly uses FLINT arf rounding; subsequent nfloat arithmetic
is approximate and is not promised correctly rounded.

## Native arithmetic and fallback

- Dispatch starts at 16 rows and ends at the existing 256-row coupled-stage cap.
  This is a conservative tested lower boundary, not a globally optimal threshold.
  The 10-row benchmark is a portable-path control. Diagonal systems retain their
  separate scalar stage blocks. No larger physical-system limit is implied.
- Native precision is the original context's bit precision plus 96 guard bits,
  rounded up to whole FLINT limbs. Accepted original precision is 54..4000 bits.
  The user-facing ODE precision range remains 2..200 digits.
- Preparation computes an approximate inverse from the LU, checks `I-M*inverse`,
  and estimates `cond_inf(M)` from the two matrix norms. It requires at least 32
  guard bits after the estimated conditioning loss and inverse residual at most
  `2**(-original_bits)`. These are approximate sanity checks, not verified bounds.
- Each solve rounds its correction back to the original bit precision before
  measuring its native residual against the retained original matrix. It uses
  `||M*x-r||inf / (1+||r||inf+||M||inf*||x||inf)` and the existing acceptance
  threshold `1000*rows*eps`. Tests independently recompute that residual in Python.
- Native arithmetic/conditioning/range failures lazily construct the portable
  matrix from immutable original inputs and use mpmath LU/residual checks. A failed
  solve replaces its cached factor once. Missing/older extensions and unsupported
  small blocks use the portable path. Aborts and deadlines propagate.
- The preparation budget counts five dense matrices against 64 MiB; only the
  original and LU remain afterward. It is not a process-RSS bound: Python inputs,
  other factor entries and FLINT scratch also take memory. Native loops check
  deadlines; a running foreign library call returns before cancellation is seen.
- The dyadic bridge requires a rebuilt CPython 3.13+, little-endian 64-bit extension
  with nfloat. There is no binary64 or decimal conversion in native matrix/solve
  arithmetic. Public output formatting remains unchanged.

`implicit_diagnostics` adds `native_factorizations`, `native_linear_solves`,
`native_fallbacks`, `max_native_condition` and `max_native_inverse_residual`.
Fallbacks count failed native attempts, not deliberate portable dispatch. The
condition and residual strings are diagnostic estimates, not accuracy guarantees.

## Reproducible performance and accuracy

[Python driver](../../tests/benchmarks/physics_n5c_radau.py),
[Python receipt](../../tests/benchmarks/physics_n5c_results.json),
[Wolfram driver](../../tests/benchmarks/physics_n5c_radau.wl), and
[matched-goal Wolfram receipt](../../tests/benchmarks/physics_n5c_mathematica.json),
and [accuracy-qualified Wolfram receipt](../../tests/benchmarks/physics_n5c_mathematica_qualified.json).
The Python driver extracts the parent Radau class verbatim and uses the same
release binary for both variants; the parent does not call the new native factor.
It asserts the new native class is available before benchmarking.

The linear workload times assembly, guarded factorization and three complete
checked corrections. Tableau generation and independent residual auditing are
outside timing. It spans 10..256 stage rows and 50/100/200 arithmetic digits.

The public workload solves `y0'=-20*y0`, `yi'=-20*yi+y(i-1)` with initial values
one on `[0,1/20]`. Every timed run includes symbolic preparation, the full solve
and 64 full-state public outputs. An independent analytic oracle checks every
value against `exp(-20*t)*sum(t**j/j!,j=0..i)` at 50 extra digits. The common
absolute error gate is `10**(-digits+6)`; both local tolerances/goals are
`10**(-digits+8)`. This is a coupled decay control, not broad stiff-physics coverage.

Mathematica uses `NDSolveValue`, `WorkingPrecision=digits+max(25,stages+12)`, both
goals initially `digits-8`, `InterpolationOrder->All` and `MaxSteps->10000`.
Those runs missed the common gate or failed/ran out of time, and are retained.
The qualified follow-up uses goals `digits-4` with the same precision and error
gate; all speed comparisons use only accepted runs. Automatic and
Extrapolation/LinearlyImplicitEuler are separate configurations. These compare
full public workflows, not identical algorithms or output objects. Python outputs
include NumericValue provenance; Mathematica returns arbitrary-precision numbers.
Neither timing includes notebook rendering. Endpoint coverage permits only
`10**(-working_precision+3)` rounding tolerance at the rational right endpoint;
it does not accept a materially partial domain.

One warm-up plus three repetitions are used, except 256-row linear cases use one
measured repetition. Each Python case runs sequentially under a 60-second,
512-MiB RSS watchdog. The limit covers warm-up, repetitions and independent audits,
so a timeout does not establish a per-solve lower bound. Mathematica uses the
existing idle Wolfbook kernel with 15-second/512-MiB additional-allocation limits
per run and bounded outer batches. Unrelated activity makes these descriptive
measurements rather than controlled universal performance claims.

The final sweep passed **22 of 26 Python cases**, with four frozen-parent
process timeouts; all 13 current-path cases passed. Peak reported RSS among completed
cases was **295.3 MiB**. The 10-row current-path case intentionally remains portable.

| Stage rows | Arithmetic digits | Parent s | Current s | Wall speedup | CPU speedup |
|---:|---:|---:|---:|---:|---:|
| 10 | 50 | 0.00298 | 0.00320 | 0.9x | 1.0x |
| 18 | 50 | 0.01125 | 0.00054 | 20.8x | 20.8x |
| 68 | 50 | 0.70198 | 0.00926 | 75.8x | 43.4x |
| 136 | 50 | 6.71744 | 0.10135 | 66.3x | 50.9x |
| 256 | 50 | process timeout | 0.22163 | — | — |
| 68 | 100 | 0.56792 | 0.01183 | 48.0x | 36.5x |
| 68 | 200 | 0.63457 | 0.02373 | 26.7x | 21.6x |
| 256 | 200 | process timeout | 0.77644 | — | — |

| States | Digits | Stages | Parent full s | Current full s | Wall speedup | CPU speedup | Mathematica Automatic s | Mathematica stiff extrapolation s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 30 | 9 | 0.59912 | 0.12101 | 5.0x | 4.8x | 0.00933 | 0.06656 |
| 4 | 30 | 17 | 5.80084 | 0.20348 | 28.5x | 21.6x | 0.03726 | 0.14823 |
| 8 | 30 | 17 | process timeout | 0.72527 | — | — | 0.07486 | 0.27803 |
| 2 | 50 | 17 | 1.96259 | 0.24010 | 8.2x | 8.0x | failed/limited | 0.99631 |
| 2 | 100 | 33 | process timeout | 1.44819 | — | — | failed/limited | failed/limited |

Mathematica remains faster on the accepted 30-digit controls. At 50 digits,
the current solver is about 4.1x faster than the accepted stiff-extrapolation
reference; Automatic returned `$Failed`. At 100 digits, Automatic returned
`$Failed` and stiff extrapolation reached its 15-second per-run limit. Those
failures do not support a speed ratio. The matched-goal receipt retains all ten
unsuccessful cases; seven stricter-goal configurations passed the common gate.

CPU ratios are included because concurrent unrelated machine activity affected
wall times substantially. The final native SHA-256 is
`c3cc2b56a65f68035415b78fa490a0b2500459e973cb57e0f7f839b4c2f99a3f`.

## Validation and deployment

**324 regression tests passed** across Radau, general ODEs, events, formulations,
sensitivities, dense output, Taylor kernels, observables, numerical acceleration,
BVPs and continuation. The 25 new tests cover entry-for-entry assembly at four
precisions, frozen and stage-dependent/diagonal and coupled matrices, pivoting,
repeated and zero right-hand sides, independent correction residuals, conditioning
rejection, malformed/range/storage bounds, deadlines/aborts, old-extension fallback,
immutable fallback inputs, cache ownership and release without cyclic GC, complete
nonlinear outputs, native stage-dependent Newton, backward integration and a
terminal event. A hot-path test forbids Python matrix assembly, LU, triangular
solves and norm calls while native corrections still succeed.

The broader regression run used separate, sequential per-file processes with
60-second/512-MiB limits and peaked at about 172 MiB. The final native test file also
passed after adding nonlinear and stage-dependent acceptance checks. Generated
`solve_ivp` documentation examples passed; only that function's details changed
in the runtime help index.

The isolated release build uses two compiler workers outside Dropbox. The shared
runtime binary is not overwritten: a coordinated rebuild is needed to activate
the new class there, and older extensions retain the tested portable fallback.
This packet adds no dependency, GPU backend or Wolfbook release and does not
create, restart or stop a Wolfram kernel.

## Credits and next native steps

Fredrik Johansson and the FLINT contributors supply
[nfloat arithmetic and LU](https://flintlib.org/doc/nfloat.html) and
[generic matrix/precomputed-LU solves](https://flintlib.org/doc/gr_mat.html).
The tested installed headers/library are FLINT 3.6.0; online documentation may
describe a newer version. Butcher/Radau and mpmath credits from D2, and the
CPython/mpmath/nanobind dyadic transport credits from N5a, continue to apply.
No third-party source is copied or newly vendored. See the
[credit ledger](numerical-methods-credits.md#n5c-native-radau-linear-algebra-28-october-2026).

Python still owns tableau construction, Jacobian cache keys, RHS/Jacobian callbacks,
Newton stage residuals/scales/updates, adaptive acceptance and Radau dense-output
construction/evaluation. N5a's general polynomial acceleration does not automatically
cover Radau's separate Dense class. The solver is not fully native.

A native-enabled profile of the four-state, 30-digit public fixture took 0.75
profiled seconds: stage steps accounted for 0.50 s cumulatively, tableau generation
0.17 s, RHS calls 0.094 s, dense construction 0.085 s and factor calls 0.066 s.
These overlap and must not be added; they show why further LU-only optimization
has limited scope in this fixture. The next sequence is:

1. Move stage residual/update/norm kernels
   together, retaining prepared native stage buffers across iterations. Also
   qualify a small precision/stage-keyed tableau cache or native coefficient
   generation; avoid a new unbounded global cache.
2. Move Radau dense coefficients and repeated values/derivatives to bounded native
   storage, preserving event and defect semantics and full public-output checks.
3. For supported symbolic RHS/Jacobian graphs, run a complete Newton trial in C++.
   Keep callbacks explicit, preserve cooperative cancellation and stream diagnostics
   at trial boundaries. Python remains the public API and fallback.
4. Separately test Jacobian graph blocks and stage transformations. The real/complex
   shifted solves in [SciPy's fixed three-stage Radau](https://github.com/scipy/scipy/blob/main/scipy/integrate/_ivp/radau.py)
   are a design reference; a 3..41-stage MP implementation needs transform-conditioning
   checks against the original matrix. No SciPy source is copied in this packet.

Each step needs independent high-precision oracles, bounded lifetime/failure tests,
frozen-parent and Mathematica full-output comparisons, updated credits and its own
commit. Native arithmetic and reduced boundary crossings should be measured
separately from a change of numerical method.

Follow-up: [N5d](physics-n5d-radau-stages.md) delivers native stage residual/update
and dense polynomial kernels. Tableau generation, callbacks and adaptive/Newton
orchestration remain Python; the remaining migration steps above are still open.

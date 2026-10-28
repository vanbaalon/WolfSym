# N5a: dyadic multiprecision dense output

28 October 2026. Baseline `c10af991fb30ea4c47453886e8ce2e3ab60544d5`.
This delivers the first bounded part of N5: cheaper transfer into and out of the
existing native polynomial evaluator. Prepared Taylor coefficient generation
and structured Radau stage factors remain separate work.

## Why this change

The D3 dense path already uses FLINT nfloat Horner arithmetic, but sends its
coefficients, arguments and results through decimal strings. A diagnostic profile
of the existing 20-parameter, 30-digit sensitivity fixture spent about 0.35 s of
1.12 profiled seconds in polynomial calls; decimal parsing and formatting were
substantial shared costs. Profiling adds overhead, so these are diagnostic
observations, not benchmark speed factors.

A second bottleneck was a hard degree limit of 256. The default 200-digit Taylor
solve in this fixture produces degree 260, forcing every dense query back to
mpmath. The new bounded degree limit is 512. At 30/50/100 digits, both old and new
routes use native arithmetic; at 200 digits, the measured change includes removal
of this fallback. Do not attribute that entire gain to binary transfer alone.

## Implementation and compatibility

`bindings/numeric_dyadic.hpp` transfers finite mpmath mantissa/exponent tuples via
CPython's public integer byte APIs and FLINT arf/fmpz. There is no binary64 or
decimal intermediate. Transfer is exact for represented points; nfloat arithmetic
still uses its own fixed precision and is not guaranteed correctly rounded.
The native result tuple is rounded by the original mpmath context when consumed.

`NFloatInterpolant.from_mpf` prepares the contiguous table; `evaluate_mpf` uses
call-local scratch and returns dyadic tuples. `_Polynomial` selects this route
when available, retaining separate real/imaginary channels and derivative tables.
The original coefficient rows remain available for defects and polynomial events.
There is no new global trajectory cache or changed public result type.

- Requires CPython 3.13+ and a rebuilt little-endian, 64-bit FLINT extension with
  nfloat. The integer byte functions joined CPython's stable ABI in 3.14.
- Older Python/extensions keep the existing decimal native adapter or mpmath
  fallback. The shared runtime binary was not replaced during this packet;
  the measured optimized binary is the isolated release build.
- Reuses the existing eighth-query preparation threshold separately for values
  and first derivatives. This packet does not claim to have retuned that threshold.
- Native degree is at most 512; native precision accepts 2–1200 digits with guard
  bits. `_Polynomial` is eligible only for internal contexts of 16–1195 digits.
  The public ODE working-precision limit remains 200 digits.
- Binary transport has a 4096-bit mantissa capacity, a 64 MiB prepared-table
  budget and 100,000 output-entry cap per native call. The table limit does not
  include the caller's original Python coefficient objects.
- Nonfinite/noncanonical tuples and unsupported exponent/mantissa ranges are
  rejected. Internal ODE callers fall back to mpmath for representational limits.
  Cancellation/deadline checks run during preparation and evaluation.
- Public NumericArray construction and decimal provenance remain timed costs.
  Binary transport does not certify the dense interpolant or global ODE error.

## Reproducible comparison

[Python driver](../../tests/benchmarks/physics_n5a_dense.py),
[Python receipt](../../tests/benchmarks/physics_n5a_results.json),
[Wolfram driver](../../tests/benchmarks/physics_n5a_dense.wl),
[extrapolation receipt](../../tests/benchmarks/physics_n5a_mathematica.json), and
[automatic-method receipt](../../tests/benchmarks/physics_n5a_mathematica_automatic.json).
The latter embeds its original source and source hash; its rejected cases do not
distinguish warnings, accuracy rejection and resource limits. Receipts retain individual
runs, hashes, failures and accuracy checks rather than only winning timings.

The coupled bidiagonal system is y0'=y0 and yi'=yi+y(i-1), with all initial values
one, on [0,1/4]. Its independent analytic control is
`yi(t) = exp(t) * sum(t**j/j!, j=0..i)`. Dimensions are 2/20/64/128 and working
digits 30/50/100/200. Every timed call includes symbolic preparation, integration
and all 64 full-state public outputs: up to 8,192 returned values. The oracle
checks every value outside timing, using 50 extra digits and a common absolute
error gate of `10**(-digits+10)`.

Python uses explicit Taylor, relative tolerance `10**(-digits+6)` and absolute
tolerance `10**(-digits+4)`. The parent class is extracted verbatim from the frozen
commit, with its degree limit restored to 256 and the original decimal native
methods. Both variants use the same release binary's unchanged legacy arithmetic
path, avoiding an unrelated whole-core build difference.

Mathematica uses WorkingPrecision=d+20, both goals d-6, InterpolationOrder=All,
and MaxSteps=10000. Automatic and documented Extrapolation/ExplicitModifiedMidpoint
are recorded separately; speed comparisons use only accepted, accurate runs.
These are public full-output workflows, not identical algorithm or output-format
implementations. Python returns provenance-bearing NumericValues; Mathematica
returns arbitrary-precision numbers. Neither benchmark includes display rendering.

One warm-up and three measured repetitions are used. Python cases run sequentially
in watchdog processes with a 60-second/512-MiB limit each. Mathematica reuses the
existing Wolfbook kernel with 30-second/512-MiB per-run constraints and bounded
outer batches. Its memory constraint limits additional allocation, not total
process RSS. No kernel is created, restarted or stopped. The first large Wolfram
batch reached its outer deadline; retained completed cases were preserved and
remaining cases were retried in smaller batches.

The machine was shared with unrelated work. CPU timing is recorded for Python;
wall-clock comparisons are descriptive medians, not a controlled performance
qualification or proof of universal superiority.

| States | Digits | Parent s | New s | Wall speedup | CPU speedup | Mathematica s |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 30 | 0.00434 | 0.00383 | 1.13x | 1.04x | 0.00438 |
| 20 | 30 | 0.04372 | 0.02451 | 1.78x | 1.52x | 0.10452 |
| 64 | 30 | 0.10094 | 0.07759 | 1.30x | 1.30x | 0.22098 |
| 128 | 30 | 0.29392 | 0.16600 | 1.77x | 1.38x | 0.38143 |
| 2 | 50 | 0.00625 | 0.00473 | 1.32x | 1.28x | 0.06980 |
| 20 | 50 | 0.05067 | 0.03825 | 1.32x | 1.29x | 0.84193 |
| 64 | 50 | 0.14010 | 0.12410 | 1.13x | 1.25x | 2.28516 |
| 128 | 50 | 0.27909 | 0.21490 | 1.30x | 1.28x | 4.79528 |
| 2 | 100 | 0.01172 | 0.00875 | 1.34x | 1.36x | 0.86036 |
| 20 | 100 | 0.08358 | 0.06480 | 1.29x | 1.28x | 7.63371 |
| 64 | 100 | 0.34599 | 0.20708 | 1.67x | 1.41x | 28.09998 |
| 128 | 100 | 0.63378 | 0.67065 | 0.95x | 1.14x | no accepted timing |
| 2 | 200 | 0.06125 | 0.01614 | 3.80x | 3.80x | no accepted timing |
| 20 | 200 | 0.74439 | 0.16171 | 4.60x | 4.04x | no accepted timing |
| 64 | 200 | 2.28118 | 0.53502 | 4.26x | 3.96x | no accepted timing |
| 128 | 200 | 4.59436 | 1.24626 | 3.69x | 3.97x | no accepted timing |

All **32 Python cases passed** the full-output analytic check. At 30–100 digits,
CPU speedups range from 1.04x to 1.52x; at 200 digits they range from
3.80x to 4.04x. The largest case improved from 4.594 s to
1.246 s wall time. Wall ratios below one are regressions in this
measurement and are retained; CPU results support lower computational cost, but
do not erase shared-machine wall-time variability. Peak observed/reported Python
child RSS was **121.6 MiB**, below the 512-MiB watchdog budget.

The Mathematica column uses the faster accepted method among the two recorded
configurations: Automatic for all 30-digit cases, Extrapolation for the accepted
50/100-digit cases. Extrapolation passed 11 cases; 128 states at 100 digits and
all four 200-digit cases timed out at 30 seconds per warm-up. Those five cases
provide no accepted speed ratio. The original Automatic experiment passed five
cases and rejected/limited eleven; its coarse failure records are preserved.
The final Python snapshot is faster than the accepted reference timings, but
the two sweeps ran at different times on a shared machine; this is not a
controlled cross-system speed guarantee. These smooth, short-interval linear
cases do not establish general solver parity.

The final Python receipt identifies native SHA-256 `c60b18ade3d3a31e109d1fb400a0a5f68744a3193cfe90d69bb917ca942bcb03`.


## Validation

The isolated optimized build passed **208 tests** covering native interpolation,
ODEs, formulations, events, sensitivities, Radau and repeated observables. New
cases exercise 30–1195-digit round trips, signs, zero, large exponents, complex
channels, derivatives, degree-260/512 polynomials, original-context rounding,
no-decimal internal preparation, malformed/nonfinite data, domain/output limits,
abort/deadline propagation and older-extension fallback. An exponent larger than
signed-long range initially exposed a `std::bad_cast`; the final adapter rejects
it with a recoverable ValueError and the regression proves mpmath fallback.
Oversized mantissas are also tested. The generated solve_ivp reference examples
passed, and only its details field changed in the help index. No public accuracy digits are inferred from
requested working digits alone.

The native build uses FLINT 3.6.0, nanobind via the existing project configuration,
Python 3.14.6, mpmath 1.3.0, NumPy 2.5.4 and SciPy 1.18.1 on macOS ARM64. It was
built outside Dropbox using two compiler workers, with neural/tests/librarylink
build targets disabled. Source and native hashes identify the measured artifact.

## Attribution and next packet

Fredrik Johansson and FLINT contributors supply
[nfloat](https://flintlib.org/doc/nfloat.html) and
[arf](https://flintlib.org/doc/arf.html); mpmath contributors supply the represented
binary points and context rounding. CPython contributors and the Python Software
Foundation supply the public [integer byte APIs](https://docs.python.org/3/c-api/long.html).
This is authored adapter code informed by WolfSymb's existing MP linear transport;
no third-party source is copied, newly vendored or installed. Existing nanobind
and FLINT dependency notices still apply. Horner evaluation is established, not a
novel algorithm claim. Wolfram Research's
[extrapolation documentation](https://reference.wolfram.com/language/tutorial/NDSolveExtrapolation.html)
informs the reference configuration only. See the
[credit ledger](numerical-methods-credits.md#n5a-dyadic-multiprecision-dense-output-28-october-2026).

**N5b is next:** profile and prepare fixed-precision Taylor coefficient kernels on
supported expression DAGs, including the preparation cost and fallback for
unsupported heads/precision. Retain full-output 2/20/64/128-state controls and add
nonlinear/cancellation cases so a linear fixture cannot dictate the dispatch.
Public value formatting is another measured cost, but changing that representation
requires its own contract and measurements. Native/structured Radau factors come
after a separate factorization/residual profile. No GPU or new numerical package
is introduced without a measured end-to-end benefit.


## N5b follow-up

[N5b](physics-n5b-taylor-kernel.md) now prepares real polynomial/rational Taylor
coefficient kernels. Its full-output experiment keeps affine graphs portable
because native point transfer did not reliably pay for their cheap recurrence.
This report remains the historical N5a measurement; N5b has separate receipts.

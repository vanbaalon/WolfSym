# N5b: prepared polynomial/rational Taylor kernels

28 October 2026. Baseline `c7286735473f96cdc5252be24e48f9b835137ad3`.
N5b moves the existing real polynomial/rational coefficient recurrence to a
prepared FLINT nfloat evaluator. It does not replace the adaptive Taylor method,
change the public solution type, or add a general transcendental JIT.

## Profile and dispatch decision

A diagnostic 20-state, 100-digit linear run spent about 0.021 of 0.168 profiled
seconds generating coefficients; early dense evaluation was the larger cost.
For a 20-state nonlinear square system, coefficients consumed about 0.609 of
0.762 profiled solve seconds, mainly mpmath multiplication and summation inside
convolutions. These are instrumented observations, not unprofiled speed factors.

The first full-output experiment enabled native preparation for every supported
graph. Its [ungated receipt](../../tests/benchmarks/physics_n5b_ungated.json)
retains the Python source, hashes and all 52 outcomes. Affine CPU ratios were
small and inconsistent, including regressions: cheaper scalar arithmetic did not
reliably amortize point transfer. The delivered automatic dispatch therefore
requires a multiplication convolution or reciprocal. Graphs containing only
inputs, constants, sums and constant scales retain the portable recurrence.
This is a graph-based decision, not a benchmark-size-specific threshold.

## Implementation and numerical limits

The new `bindings/numeric_taylor.hpp` shares N5a's exact dyadic transport and is
bound from the existing numeric translation unit. No CMake dependency or source
list change is needed. `NFloatTaylorProgram` validates a topological instruction
graph and owns its immutable precision/context/constants. Each `start` creates
an independent jet; `extend` computes only the missing orders. Jets retain the
plan's lifetime even if its Python wrapper is discarded. No trajectory state is
cached globally or reused between initial states.

Supported instructions are input, constant, sum, constant scale, multiplication
convolution and reciprocal recurrence. Integer powers already lower to these
instructions. FLINT's reverse dot product evaluates the convolution. Output
coefficients return through dyadic tuples and are rounded to the original mpmath
context. Native arithmetic uses 96 extra requested bits, rounded to full limbs.
Changing the context precision prepares a fresh plan.

- Automatic use requires the rebuilt CPython 3.13+, little-endian 64-bit FLINT
  extension and internal context precision of 16–1195 digits. Public ODE working
  digits remain limited to 200. Older extensions preserve the existing path.
- At most 512 states, 4096 nodes, 1024 operands per sum and degree 512. A jet
  allocates at most 64 MiB of native coefficient storage and returns at most
  100,000 state coefficients. The prepared constant table and Python input/output
  objects are additional storage; the 64-MiB bound is not a process RSS guarantee.
- Complex constants/states, transcendental instructions and noninteger powers
  retain the portable Taylor recurrence. Higher orders and unsupported native
  precision/layout/ranges also fall back; this packet does not expand head support.
- At sums and convolutions, a result whose exponent drops excessively relative
  to the largest term (including exact cancellation to zero) rejects the native
  jet. The threshold leaves 32 bits of the extra precision unused as a margin.
  This is a conservative dispatch guard, not a rigorous condition estimate.
- On a representational, storage or cancellation rejection, the Python adapter
  drops native scratch and recomputes from the original step state. A rejected
  jet cannot be extended again. Previously yielded snapshots remain unchanged;
  a recomputed larger prefix may differ in final rounding bits from an earlier
  native prefix. Cancellation/deadline exceptions propagate rather than trigger
  numerical fallback.
- Existing trial-order selection, three sampled defect checks, step limits,
  events and public result provenance remain unchanged. Fixed-precision nfloat
  arithmetic is approximate, not guaranteed correctly rounded or a certified
  enclosure of the true ODE solution.

## Full-output measurements

[Python driver](../../tests/benchmarks/physics_n5b_taylor.py),
[final Python receipt](../../tests/benchmarks/physics_n5b_results.json),
[Wolfram driver](../../tests/benchmarks/physics_n5b_taylor.wl), and
[fresh Mathematica receipt](../../tests/benchmarks/physics_n5b_mathematica.json).
The frozen baseline imports the exact previous TaylorProgram source from the
commit above; both variants use the same new release binary and N5a dense path.
This isolates coefficient preparation/evaluation without conflating N5a gains.

All timings include symbolic preparation, integration and 64 full-state public
outputs, up to 8192 values. The analytic oracle runs outside the timer. There is
one warm-up and three measured repetitions. Parent/new subprocess order alternates
between cases, with only one benchmark process running at a time. Each Python
process has a 60-second and 512-MiB watchdog, including warm-up and oracle work.

- Coupled linear: y0'=y0, yi'=yi+y(i-1), initial values one, interval [0,1/4].
  The control is exp(t) times the ith partial sum of the exponential series.
  Dimensions 2/20/64/128 at 30/50/100/200 digits.
- Coupled nonlinear (`square` in the receipts): yi'=y0*yi, all initial values one,
  interval [0,1/8]. Every component has the independent control 1/(1-t).
  Dimensions 2/20/64/128 at 50 and 200 digits.
- Cancellation control: 20 states, 100 digits, yi'=10^60-yi, yi(0)=10^60-1.
  The small observable 10^60-yi equals exp(-t). Its absolute error gate is 1e-30,
  explicitly allowing the 60 digits consumed by the large represented offset.
  This affine case stays portable; separate unit tests force native cancellation
  and exercise recovery in nonlinear graphs.
- Unsupported-head control: two states, 50 digits, yi'=sin(t), yi(0)=1, with
  control 2-cos(t). It verifies the ordinary portable route remains available.

Python uses explicit Taylor with relative tolerance 10^(-d+6), absolute tolerance
10^(-d+4), and the common absolute oracle gate 10^(-d+10), except the stated
cancellation control. Every returned value is checked with 60 extra oracle digits.
The solution type, number of requested outputs and precision are not reduced to
obtain a timing improvement.

Fresh Mathematica references use the same full outputs, WorkingPrecision=d+20,
AccuracyGoal=PrecisionGoal=d-6, InterpolationOrder=All, and MaxSteps=10000. Both
Automatic and documented Extrapolation/ExplicitModifiedMidpoint are tested for
the 50-digit nonlinear cases; 30-digit linear references use Automatic. Bounded
200-digit nonlinear probes use Extrapolation. Each run has a 15-second and
512-MiB additional-allocation limit; failed accuracy checks, messages and timeouts
are retained and supply no speed-win denominator. N5a's other linear references
remain historical evidence, not fresh N5b runs.

Mathematica returns arbitrary-precision numbers; Python returns provenance-bearing
NumericValues. Both include their public output costs, not display rendering.
The machine was shared with other work and cross-system sweeps were sequential,
not a controlled alternating timing experiment. Python CPU times help separate
computational work from wall-time variation; neither proves general solver parity.

All **52 Python cases passed** the full-output analytic gate. Nonlinear CPU
speedups range from **1.63x to 4.71x**. The 128-state, 200-digit
nonlinear case fell from **12.69 s to 2.90 s**, with all
8192 values returned. Peak Python child RSS was **140.7 MiB**.

| Case | States | Digits | Parent s | New s | Wall speedup | CPU speedup | Mathematica s |
|---|---:|---:|---:|---:|---:|---:|---:|
| square | 2 | 50 | 0.01856 | 0.02131 | 0.87x | 1.63x | 0.05946 |
| square | 20 | 50 | 0.26950 | 0.07504 | 3.59x | 2.04x | 0.43833 |
| square | 64 | 50 | 0.66500 | 0.34261 | 1.94x | 1.98x | 1.06191 |
| square | 128 | 50 | 1.42066 | 0.75713 | 1.88x | 2.02x | 2.47297 |
| square | 2 | 200 | 0.28092 | 0.10038 | 2.80x | 4.02x | 15 s limit |
| square | 20 | 200 | 3.28632 | 0.75410 | 4.36x | 4.71x | 15 s limit |
| square | 64 | 200 | 6.79279 | 1.66550 | 4.08x | 4.53x | not rerun |
| square | 128 | 200 | 12.68983 | 2.90057 | 4.37x | 4.42x | not rerun |

The two-state, 50-digit nonlinear wall median regressed despite lower CPU time;
there is no uniform latency-win claim on this shared machine.

The Mathematica column selects the faster accepted method when both were tested.
There are 12 passed method/case records covering eight distinct problems; both
200-digit probes timed out during warm-up. Those timeouts supply no speed ratios.
No claim is made about the unmeasured 64/128-state 200-digit references.

The following are **portable-path controls**, not native acceleration claims.
Both variants use the same affine/transcendental arithmetic; the new variant
adds eligibility checks. CPU and wall variation is retained, including ratios
below one. Small low-precision calls remain a weak point against Mathematica.

| Case | States | Digits | Parent s | New s | Wall speedup | CPU speedup | Mathematica s |
|---|---:|---:|---:|---:|---:|---:|---:|
| linear | 2 | 30 | 0.00419 | 0.00598 | 0.70x | 0.81x | 0.00306 |
| linear | 20 | 30 | 0.07346 | 0.07376 | 1.00x | 1.02x | 0.02615 |
| linear | 64 | 30 | 0.24721 | 0.25041 | 0.99x | 1.00x | 0.09245 |
| linear | 128 | 30 | 0.45957 | 0.62211 | 0.74x | 0.94x | 0.22786 |
| linear | 2 | 50 | 0.00611 | 0.00676 | 0.90x | 1.02x | not rerun |
| linear | 20 | 50 | 0.06048 | 0.10768 | 0.56x | 0.95x | not rerun |
| linear | 64 | 50 | 0.25969 | 0.31350 | 0.83x | 1.04x | not rerun |
| linear | 128 | 50 | 0.69704 | 0.69809 | 1.00x | 1.01x | not rerun |
| linear | 2 | 100 | 0.01220 | 0.00960 | 1.27x | 1.07x | not rerun |
| linear | 20 | 100 | 0.20309 | 0.20893 | 0.97x | 0.98x | not rerun |
| linear | 64 | 100 | 0.33731 | 0.32158 | 1.05x | 1.02x | not rerun |
| linear | 128 | 100 | 1.08364 | 1.01906 | 1.06x | 1.02x | not rerun |
| linear | 2 | 200 | 0.01892 | 0.03439 | 0.55x | 1.01x | not rerun |
| linear | 20 | 200 | 0.20518 | 0.23611 | 0.87x | 1.02x | not rerun |
| linear | 64 | 200 | 1.41525 | 1.28262 | 1.10x | 0.99x | not rerun |
| linear | 128 | 200 | 2.32826 | 1.91895 | 1.21x | 1.00x | not rerun |
| cancellation | 20 | 100 | 0.18307 | 0.14803 | 1.24x | 0.99x | not rerun |
| unsupported | 2 | 50 | 0.00887 | 0.01108 | 0.80x | 1.00x | not rerun |

The final native SHA-256 is `cf4107fea7d2aa95014fd11559c0fb736e1c6f9399ffe597f86b0a824a128883`.


## Validation and deployment

The final **236-test** numerical regression suite passed, covering ODEs, events,
sensitivities, formulations,
Radau, dense interpolation and repeated observables. New tests check analytic
coefficients at 30/50/100/200/1195 digits, values and derivatives, backward solves,
owned prefixes, independent initial states, plan/jet lifetime, changed precision,
unsupported/complex/old-extension fallbacks, late failure after a yielded prefix,
severe cancellation, malformed graphs, bounds, deadlines and targeted aborts.
The generated solve_ivp examples also passed; only its details field changed
in the runtime help index.

The release build and numerical tests run outside Dropbox with two compiler
workers. Dependencies remain Python 3.14.6, FLINT 3.6.0, mpmath 1.3.0, NumPy 2.5.4,
SciPy 1.18.1 and the project's existing nanobind. Receipts identify the source and
native hashes. The shared runtime binary is deliberately not replaced during
integration; it retains the compatible fallback until a coordinated rebuild.
No Wolfbook release, kernel creation/restart/stop, GPU backend or new dependency
is part of this packet.

## Credits and next work

Francesco Biscani and Dario Izzo's
[2021 Taylor-method paper](https://arxiv.org/abs/2105.00800) and the
[heyoka project](https://github.com/bluescarni/heyoka) inform the arithmetic-graph
approach. WolfSymb already had the portable recurrences. This is an authored
native implementation of a bounded subset; no heyoka code or LLVM JIT is used.
Fredrik Johansson and the FLINT contributors supply
[nfloat and its reverse dot product](https://flintlib.org/doc/nfloat.html).
Current online documentation can describe a later version than the tested 3.6.0.
N5a's CPython, mpmath and nanobind transport credits still apply. No third-party
source is copied or newly vendored; existing dependency notices remain in force.
See the [credit ledger](numerical-methods-credits.md#n5b-prepared-polynomialrational-taylor-kernels-28-october-2026).

The [N5c follow-up](physics-n5c-radau-native.md) delivers native MP Radau
assembly, factors and checked corrections; structured stage reductions remain
separate work.
Early dense evaluation and public value formatting remain visible Taylor costs.
Complex/transcendental native recurrence needs separate accuracy and performance
qualification; it is not implicitly covered by this delivery.

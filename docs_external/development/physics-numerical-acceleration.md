# Numerical acceleration after Stage 5

The implementation order is native batched interpolation, native bracketed roots
with method comparisons, safeguarded Taylor-mode Halley, then mixed-precision and
sparse system solves. Each completed part is committed independently.

## Part 1: prepared native interpolation

Implemented `InterpolatingFunction.evaluate_many(points, digits=15, order=0)`.
The result is a `NumericArray` of shape `(len(points), *interpolant.shape)`.
Orders 0–3, nonuniform knots, unsorted queries, complex vector data, and explicit
polynomial extrapolation are supported. For example:

```python
from fractions import Fraction
import wolfsymb as w
f = w.interpolation([0, 1, 2], [0, 1, 8], derivatives=[0, 3, 12])
y = f.evaluate_many([Fraction(1, 3), Fraction(3, 2)], digits=80)
dy = f.evaluate_many([Fraction(1, 3), Fraction(3, 2)], digits=80, order=1)
```

Machine batches use C++ doubles. Multiprecision uses contiguous FLINT `nfloat`
coefficients, following Johansson's [2025 vector-friendly floating-point work](https://www.lix.polytechnique.fr/max/max-web/max/events/2025/aca-2025-ss15-abstracts/abstract-Fredrik_Johansson.pdf).
At 50/80 digits the native arithmetic has 256/384 bits, including guard precision.
Exact rational query inputs pass directly to FLINT, avoiding an mpmath/decimal
round trip at every point. Multiprecision scalar calls also use this backend.
Older FLINT builds without nfloat, or requests above 1200 digits, retain the Python
fallback. The machine scalar path retains its small-call implementation.

No precision promotion or certification is implied. Data precision limits,
finite real query checks, domain rejection, separate source/interpolation errors,
and explicit lossy NumPy conversion are retained. Knots which collapse at the
working precision are rejected. Native tables are cached by precision/order with
bounded cache size; mutable scratch belongs to each call.

### Validation and observed timings (2026-10-27)

25 new test cases exercise 15/50/80/1200-digit native evaluation, 1300-digit
fallback, derivatives, exact endpoint conventions, close knots, complex vectors,
empty queries, and invalid input. The 27 Stage-5 tests and 27 frozen Mathematica
checks also pass. Broader integration checks exposed six stale Stage-1 tests which
still treated `HarmonicNumber` as unsupported after Stage 4 implemented it; these
fixtures now use an explicit unknown `System` symbol, preserving their rejection,
source-location and no-session-mutation assertions.

Fresh Mathematica 15.0.1 comparisons use the existing Wolfbook kernel and the
committed `physics_acceleration_interpolation.{py,wl}` drivers. They test 129 knots
and batches of 100 and 10,000 varying, unsorted points. Python includes exact input
conversion and public result construction; Mathematica maps over preconverted
inputs. Every Python output is checked against an independent exact rational
polynomial/linear reference at higher precision. Prepared-data construction and
display are excluded in both systems. The frozen JSON records methodology and
versions; timings are observations on a shared machine.

For 10,000-point batches, microseconds per point:

| Case | Digits | WolfSymb | Mathematica | Mathematica / WolfSymb |
|---|---:|---:|---:|---:|
| Linear | 15 | 1.81 | 0.53 | 0.29x |
| Linear | 50 | 3.39 | 1.20 | 0.35x |
| Linear | 80 | 2.12 | 1.21 | 0.57x |
| Hermite | 50 | 1.93 | 2.11 | 1.09x |
| Hermite | 80 | 2.21 | 2.12 | 0.96x |
| Hermite derivative | 50 | 1.97 | 2.32 | 1.18x |
| Hermite derivative | 80 | 2.19 | 2.45 | 1.12x |

The earlier Stage-5 multiprecision scalar interpolation cost roughly 13–14 µs;
a focused varying-point microbenchmark now measures about 3.5–3.7 µs for scalar
calls and 1.8–2.0 µs in native batches. The more extensive benchmark above uses a
wider, unsorted query distribution. Hermite and derivative batches approach or
slightly beat Mathematica, but machine and multiprecision linear interpolation
remain slower. There is no all-cases-faster claim. Python conversion and individual
`NumericValue` construction now dominate cheap linear interpolation; packed output
storage is a separate potential follow-up, not silently substituted for the public
result type.

## Part 2: native bracketed roots

`find_root(..., bracket=(a,b), method='auto')` now uses native ITP for supported
real scalar expression DAGs at 2–1200 digits. Supported operations are arithmetic,
integer and real powers, exp/log, sin/cos/tan and hyperbolic functions. Constants
are prepared once, and iterations never call back into Python. The native loop
releases the GIL and checks the existing abort/deadline controls. Unsupported
expressions retain safeguarded Newton (multiprecision) or SciPy Brent (machine).

Explicit Python methods are `itp`, `bisect`, `newton`, `brent`, and `toms748`.
ITP and bisection also have portable callback paths; the two SciPy methods are
machine precision only and reject precision promotion. ITP uses the published
interpolate–truncate–project construction with k1=0.2/initial_width, k2=2 and n0=1;
see the [primary implementation documentation](https://paulnorthrop.github.io/itp/reference/itp.html).
The projection budget uses a conservative fixed absolute tolerance. The residual
test remains mandatory, so a narrow bracket around a discontinuity cannot by
itself report convergence. The native loop validates the actual serialized output
point, counts that evaluation, and preserves explicit evaluation/iteration,
stagnation, nonfinite and output-precision failure reasons. These are uncertified
point estimates; continuity is still an input assumption.

18 additional tests cover method agreement, powers and elementary heads, sign
orientation, poles, deadlines, domains, insufficient budgets, callbacks and output
rounding. The existing 27 numerical workflow tests pass, as do the 27 frozen
Stage-5 reference checks. The broader selected regression set contains 257 cases.

The new root benchmark has six functions at three precisions, with a 500-iteration
budget: cosine, cubic, exponential, flat seventh-order zero, oscillatory sine,
and logarithm. It compares ITP, safeguarded Newton and bisection at all precisions,
and SciPy Brent/TOMS 748 at machine precision. Root error and residual are checked
independently at digits+40; raw times and evaluation counts are committed. The
flat-root Newton cases can reach the iteration budget and are reported as such.
Mathematica Brent also reaches that budget at 80 digits on the flat case; its
failure is recorded and excluded from speedup ratios.

Native ITP has lower observed medians in 9/17 comparisons where both it and
Mathematica converged. Representative microseconds per public solve:

| Case | Digits | Native ITP | Previous safeguarded Newton | Mathematica Brent |
|---|---:|---:|---:|---:|
| Cosine | 15 | 16.6 | 29.0 | 25.3 |
| Cosine | 50 | 45.5 | about 220 | 45.2 |
| Cosine | 80 | 40.4 | about 270 | 39.5 |
| Cubic | 80 | 32.9 | see raw results | 36.5 |
| Exponential | 50 | 31.3 | see raw results | 37.7 |
| Flat zero | 50 | 95.8 | iteration-limited | 1210.6 |

ITP substantially improves the old multiprecision loop but does not beat
Mathematica on every function. Remaining overhead includes conversion/reporting
and extra iterations near a flat or nearly rounded zero. Higher-order iteration
is the next experiment; no root-result cache or reduced accuracy target is used.

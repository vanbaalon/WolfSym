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

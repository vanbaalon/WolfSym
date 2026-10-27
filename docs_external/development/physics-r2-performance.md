# R2 performance follow-up: prepared designs and local polynomials

27 October 2026. Parent: `48768f6`. This optimizes existing R2 behavior; R3 remains
planned. No native binary, result representation or requested precision changes.

## Changes and preserved contracts

Profiles identified scalar conversion, repeated NumericFunction dispatch and
polynomial preparation as avoidable costs around the small SVD solve.

- Linear fitting prepares the trusted expression DAG once for 32 or more samples.
  Machine real arithmetic (addition, multiplication and bounded integer powers)
  evaluates in NumPy batches. The graph budget is 2048 nodes/8192 edges and the
  batch budget is approximately 8 MiB of intermediate arrays, in addition to the
  design and public outputs. Generic supported operations use the prepared scalar
  program; oversized/unsupported graphs retain NumericFunction evaluation.
  The operation order is retained; polynomial expansion and reassociation are not
  used. Exceptional intermediate arithmetic falls back so a pole cannot silently
  become a finite sample. The existing 250000 design-entry limit still applies.
- Unit weights skip repeated conversions and square roots; nonunit weights compute
  one square root per sample. GELSD/mpmath SVD, rank/conditioning, rounded public
  coefficients and the full eager residual vector remain. Residual sums retain
  compensated `fsum`; no normal equations are introduced.
- Machine local-cubic interpolation batches the same nearest-midpoint stencil,
  divided-difference and local-power recurrence for 32 or more knots, up to 250000
  knot/value entries. NumPy is optional here: absent NumPy, small tables and MP
  retain scalar preparation. The linear Python default and other methods do not
  change. Exact/mixed input validation and source precision remain guarded.
- Coefficient packing and analytic piece integration reuse these arrays. Scalar
  Horner evaluation converts array rows to Python scalars to preserve complex
  derivatives. Left-piece knot conventions, vector/complex values, extrapolation,
  reversed bounds and the source-error ledger remain unchanged.
- Builtin floats avoid unnecessary multiprecision/type dispatch in validation and
  NumericValue construction. Full NumericValue outputs and their validation remain;
  signed zero, nonfinite rejection and lower-precision input rejection are tested.

## Measurement

The same [Python driver](../../tests/benchmarks/physics_r2_performance.py) ran on
frozen parent/new code in sequential **A–B–B–A** order, five samples per process.
Each table entry pools ten Python samples; Mathematica uses five samples from the
[authored Wolfbook notebook](../../tests/benchmarks/physics_r2_performance.wb),
run on the existing kernel. No downloaded notebook was executed. The frozen
parent numerics match `48768f6`; both variants use the same frozen native binary.

Input construction and analytic checks are outside the timer; API preparation,
full output construction, interpolation midpoint evaluations and its integral are
inside. First calls/imports are retained. Medians primarily represent warm-library
costs, not cold start. Python 3.14.6, NumPy 2.5.4, SciPy 1.18.1, mpmath 1.3.0;
Mathematica 15.0.1 on macOS ARM64. No BLAS thread override was set.

| Case | Digits | Samples | Parent ms | New ms | Speedup | Mathematica ms |
|---|---:|---:|---:|---:|---:|---:|
| Fit | 15 | 16 | 0.231 | 0.165 | 1.40× | 0.031 |
| Interpolation + values + integral | 15 | 16 | 0.359 | 0.124 | 2.88× | 0.047 |
| Fit | 15 | 256 | 2.115 | 0.674 | 3.14× | 0.037 |
| Interpolation + values + integral | 15 | 256 | 2.890 | 1.100 | 2.63× | 0.648 |
| Fit | 15 | 4096 | 33.411 | 6.727 | 4.97× | 0.363 |
| Interpolation + values + integral | 15 | 4096 | 47.405 | 14.804 | 3.20× | 10.559 |
| Fit | 15 | 16384 | 143.907 | 27.103 | 5.31× | 1.304 |
| Interpolation + values + integral | 15 | 16384 | 202.905 | 72.902 | 2.78× | 38.829 |
| Fit | 50 | 16 | 1.766 | 1.592 | 1.11× | 0.227 |
| Interpolation + values + integral | 50 | 16 | 1.473 | 1.431 | 1.03× | 0.132 |
| Fit | 50 | 256 | 14.334 | 12.737 | 1.13× | 0.572 |
| Interpolation + values + integral | 50 | 256 | 23.905 | 18.565 | 1.29× | 2.008 |
| Fit | 50 | 4096 | 289.439 | 236.179 | 1.23× | 10.856 |
| Interpolation + values + integral | 50 | 4096 | 363.544 | 305.113 | 1.19× | 33.339 |

Machine fitting improves about 5× at 4096/16384 samples; machine interpolation
improves about 3×. **Mathematica is still faster on every measured row.** Fitting
outputs also differ: WolfSymb constructs residual NumericValues, singular values,
rank and condition metadata, while FindFit returns parameter rules. These are
observed API costs, not an equal-output factorization race. MP Python data start
as exact rationals with guard precision; Wolfram data start at 50 digits.

This shared desktop had substantial timing variation: the new 4096-sample fit
process medians were 9.64 and 5.94 ms; its 50-digit medians were 327 and 173 ms.
The pooled MP ratios and small controls do not establish robust speedups. The MP
local-cubic change only removes discarded provisional linear coefficients; the
machine batching mechanism does not accelerate MP arithmetic. Retain the full
samples when reproducing these claims on a quiet host.

Python fit coefficients match the analytic control at public precision. Machine
interpolation maximum error is below 1e-14; 50-digit interpolation error is below
1e-48. The exact cubic integral agrees at public precision. These deliberately
simple controls test implementation overhead and scaling, not conditioning of all
models. Weighted/nonpolynomial/rank-deficient/complex/irregular-grid cases are
covered separately by scalar-path regression tests.

Raw data: [parent A](../../tests/benchmarks/physics_r2_performance_parent_a.json),
[new A](../../tests/benchmarks/physics_r2_performance_new_a.json),
[new B](../../tests/benchmarks/physics_r2_performance_new_b.json),
[parent B](../../tests/benchmarks/physics_r2_performance_parent_b.json),
[Mathematica](../../tests/benchmarks/physics_r2_performance_mathematica.json).
Each Python file records runtime source/native/driver SHA-256 values. Peak process
RSS was 130–134 MiB, including imports and allocator high-water marks; below the
512 MiB review budget. Largest case: 16384 rows and two fit parameters. Each
process used a 60-second external timeout. Reproduce with the driver arguments
`--output FILE --repeats 5`, changing only the imported runtime for parent/new.

## Validation, credits and next work

263 targeted Python tests pass, including 14 new optimized-versus-scalar and
validation cases. Coverage includes numerical workflows, roots, acceleration,
ODE formulations, quadrature, constraints, conversion and editor metadata.
The public fitting/interpolation reference examples are checked separately.

This is original batching/adapter code using existing dependencies, with no
third-party source copied. Credit NumPy 2.5.4 contributors for array operations;
its [broadcasting documentation](https://numpy.org/doc/stable/user/basics.broadcasting.html)
explains moving loops into compiled operations and avoiding excessive temporary
arrays. Credit the existing SciPy/LAPACK GELSD and mpmath SVD implementations and
established Newton/Lagrange polynomial methods as detailed in the
[method ledger](numerical-methods-credits.md). No novel factorization algorithm,
GPU acceleration or newly reviewed R3 method is claimed implemented.

Next performance experiments should measure a native prepared-design/residual
pipeline while retaining full diagnostics, and an MP thin QR/SVD backend on tall
and ill-conditioned controls. Output construction is still material for cheap
machine models. Do not change output representation to claim a speedup. GPU
transfer/launch overhead is not justified by these two-parameter CPU controls;
R3 stiff integration remains the next capability stage.

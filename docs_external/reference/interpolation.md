# interpolation

> `interpolation(knots, values=None, *, derivatives=None, method=None, extrapolation="error", source_error=None, interpolation_error=None)`  
> Construct a one-dimensional interpolant with a declared polynomial method.

*Module:* `wolfsymb`

## Details

- Python defaults to linear with sampled values, or hermite when derivatives are supplied. method may be linear, hermite, cubic, local-cubic or pchip. cubic uses local four-knot polynomial slopes in C1 Hermite pieces; local-cubic uses the four nearest knots to each interval midpoint, preferring a centered window on distance ties, and can have derivative jumps. pchip uses shape-preserving real Hermite slopes (componentwise for vectors). Tables with fewer than four knots reduce the local polynomial degree. Supply one first derivative per knot for piecewise cubic Hermite. Accepts scalar, vector or complex values; knots must be real, finite and strictly increasing. Data can also be pairs [(x0,y0),...].
- The returned InterpolatingFunction is callable, supplies derivative(x,order=1,digits=15) through order 3, and adapts to NumericFunction for root solving. evaluate_many(points,digits=15,order=0) evaluates a batch to a NumericArray of shape (number_of_points, *value_shape), using native double/nfloat tables where available. local-cubic uses the left interval at interior knots; other methods use the right interval; at the last knot it uses the left interval. High derivatives need not be continuous.
- The default extrapolation="error" rejects points outside the knot range. "polynomial" extends the nearest end polynomial and makes no accuracy promise.
- Machine data cannot support a 50-digit request. Exact data can be processed at higher precision but this does not reduce interpolation error. error_info keeps source_error and interpolation_error separately; they are caller estimates, are not propagated into an output enclosure, and default to unknown.
- Mathematica conversion and native WS default to local-cubic for {{x,y},...}; explicit InterpolationOrder->1 selects linear. Explicit order 3 with supplied derivative rows {{{x},y,dy},...} uses Hermite. This is a tested one-dimensional subset of Mathematica conventions, not full interpolation equivalence. Multidimensional grids, Automatic derivatives and PeriodicInterpolation are rejected. Native WS Hermite rows use {x,y,dy}.
- Machine local-cubic preparation batches 32 or more knots up to 250000 knot/value entries when NumPy is available; scalar preparation remains the fallback. Complex/vector results, knot conventions, source precision and full NumericValue outputs are preserved. See [performance details](../development/physics-r2-performance.md).
- integrate(a,b,digits=15,report=False) integrates the stored polynomial pieces analytically, splitting at knots and handling reversed bounds. report=True returns InterpolationIntegral: value, working_digits, unchanged error_info, quadrature_error=0, roundoff_error=None, certified=False. Zero quadrature error describes polynomial integration only; data/model errors remain unknown unless supplied and are not propagated as rigorous bounds. Native WS interpolationIntegral(f,a,b,digits) returns the value.
- A callable interpolant can remain bound in a WS/Mathematica bridge session and be evaluated there. Bare interpolation/function objects have no standalone Mathematica serialization; only their evaluated scalar/vector values do.

## Examples

### Basic examples

```ws
f := interpolation({{0,1,-2},{1,0,1}})
f(1/2)
```
```text
0.125
```

```python
f=interpolation([0,1,2],[1,0,5],derivatives=[-2,1,10]); f(Fraction(1,2)),f.derivative(Fraction(1,2))
```
```text
= (NumericValue(real='0.125', imag='0', digits=15, error=None, certified=False, source='interpolant; data and interpolation errors separate'), NumericValue(real='-1.25', imag='0', digits=15, error=None, certified=False, source='interpolant; data and interpolation errors separate'))
```

```python
interpolation([0.,1.],values=[0.,2.]).error_info
```
```text
= {'source_error': None, 'interpolation_error': None, 'certified': False}
```

```python
f=interpolation([0,1,2],[0,1,8],derivatives=[0,3,12]); f.evaluate_many([Fraction(1,3),Fraction(3,2)],digits=80).shape
```
```text
= (2,)
```

```python
f=interpolation([0,1,2,3],[0,1,8,27],method="local-cubic"); float(f.integrate(0,1))
```
```text
= 0.25
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `values` |  | `None` |  |

## Errors

- `E_DOMAIN`: unsupported precision/domain/backend or nonconvergent script FindRoot

## Algorithms and credits

See the [Stage 5 contract, backend inventory and measured comparison](../development/physics-stage5-report.md). See also the [native acceleration methods and benchmarks](../development/physics-numerical-acceleration.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Optional runtime dependencies: mpmath>=1.3; SciPy for Brent/TOMS 748, sparse LU and mixed-precision acceleration; NumPy for machine systems of dimension >=3. No additional numerical imports happen until use.

## Related functions

[`find_root`](find_root.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`evaluate`](evaluate.md)

## Guides

[Numerical functions, local roots and interpolation](guide-numeric-workflows.md)

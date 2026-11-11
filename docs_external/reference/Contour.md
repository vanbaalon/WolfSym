# Contour

> `Contour(variable, path, parameter, start, end)`  
> Define an oriented symbolic complex path with an exact Jacobian.

*Module:* `wolfsymb`

## Details

- variable and parameter must be distinct symbols. path depends only on parameter. One scalar symbolic integrand and one contour are supported; the adapter substitutes the path and multiplies by its derivative. Reverse start/end to reverse orientation.

## Examples

### Basic examples

```python
r=nintegrate(1/z,Contour(z,exp(I*t),t,0,2*pi),digits=30); r.converged,r.value
```
```text
= (True, NumericValue(real='0.0', imag='6.28318530717958647692528676656', digits=30, error='1.25663706143591729888830354023e-28', certified=True, source='quadrature; separate error evidence'))
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported method, singularity, domain or precision promotion
- `E_NUMERICAL_PRECISION`: failed script quadrature

## Algorithms and credits

See the [Stage 8 report](../development/physics-stage8-report.md) and [method credits](../development/numerical-methods-credits.md). Scalar symbolic integration reuses Arb; callbacks use SciPy QUADPACK or mpmath. Rectangular cubature uses SciPy Genz–Malik. Polynomial moments are reduced exactly before numerical evaluation.

## Related functions

[`nintegrate`](nintegrate.md) · [`Contour`](Contour.md) · [`QuadratureResult`](QuadratureResult.md) · [`numericQ`](numericQ.md) · [`integration.integrate_numeric`](integration.integrate_numeric.md) · [`numeric_function`](numeric_function.md) · [`solve_ivp`](solve_ivp.md)

## Guides

[Numerical integration and observables](guide-numeric-quadrature.md)

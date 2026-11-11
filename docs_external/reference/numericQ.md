# numericQ

> `numericQ(value)`  
> Script predicate for values that can be evaluated numerically.

*Module:* `wolfsymb`

## Details

- True for numeric data and closed expressions supported by the numeric backend; False for symbolic variables, unsupported symbolic heads and booleans. Unlike a purely syntactic number test, pi is numeric. Used by converted NumericQ guards.

## Examples

### Basic examples

```ws
{numericQ(pi),numericQ(x),numericQ(true)}
```
```text
{true, false, false}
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

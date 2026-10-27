# reduce_real

> `reduce_real(condition, variable, *, parameters=None, excluded=(), max_degree=64, max_atoms=128)`  
> Return the exact real solution set of a univariate rational-polynomial predicate.

*Module:* `wolfsymb`

## Details

- Boolean and/or/not of eq/ne/lt/le/gt/ge with rational coefficients. Algebraic endpoints are exact root objects. Repeated roots, isolated points and strict/non-strict boundaries are retained. No general CAD or symbolic-parameter case split.
- parameters assigns exact rational constants to symbols other than the solved variable. excluded contains additional predicates. Every retained denominator must be nonzero, including across Boolean branches. Python expressions already simplified before this call cannot recover erased source poles; supply excluded. Converted Reduce preserves source poles.
- Returns RealSet. Its condition is an ordinary Boolean expression. Converted Reduce requires explicit Reals and one variable; a default complex-domain call is rejected.

## Examples

### Basic examples

```python
r=reduce_real(ge((x*x-2)/(x-1),0),x)
len(r.intervals),r.contains(1),r.contains(sqrt(2))
```
```text
= (2, False, True)
```

```ws
reduceReal(x^2 <= 4 && x != 0,x)
```
```text
-2 <= x && x < 0 || x <= 2 && 0 < x
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `parameters` |  | `None` |  |
| `excluded` |  | `'()'` |  |
| `max_degree` |  | `64` |  |
| `max_atoms` |  | `128` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)

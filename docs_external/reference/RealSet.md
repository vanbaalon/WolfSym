# RealSet

> `RealSet`  
> An exact union of ordered disjoint real intervals.

*Module:* `wolfsymb`

## Details

- Fields: variable, intervals, excluded, exact. contains uses exact algebraic comparison; condition reconstructs a Boolean Expr; witnesses(count) returns exact distinct points.

## Examples

### Basic examples

```python
reduce_real(gt(x,0),x).contains(2)
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `excluded` | tuple | `'()'` |  |
| `exact` | bool | `True` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)

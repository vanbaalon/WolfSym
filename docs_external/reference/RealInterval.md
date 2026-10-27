# RealInterval

> `RealInterval`  
> A closed/open interval or isolated point.

*Module:* `wolfsymb`

## Details

- lower/upper are exact algebraic Expr endpoints; None denotes the corresponding infinity. Equal closed endpoints denote an isolated point.

## Examples

### Basic examples

```python
reduce_real(eq(x*x,2),x).intervals[0].lower_closed
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `lower_closed` | bool | `False` |  |
| `upper_closed` | bool | `False` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)

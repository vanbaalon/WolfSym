# MinimumResult

> `MinimumResult`  
> A local numerical candidate and independent diagnostics.

*Module:* `wolfsymb`

## Details

- Fields: value, point, variables, converged, reason, iterations, evaluations, stability, method, working_digits, global_certified=False, source_error_info. rules maps variables to NumericValue points. evaluations counts objective/derivative batches, including validation, rather than scalar arithmetic.

## Examples

### Basic examples

```python
find_minimum((x-1)**2,x,0).global_certified
```
```text
= False
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `global_certified` | bool | `False` |  |
| `source_error_info` | object | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)

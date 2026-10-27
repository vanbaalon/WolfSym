# MultistartResult

> `MultistartResult`  
> A reproducible collection of local search results.

*Module:* `wolfsymb`

## Details

- Fields: best, candidates, seed, starts, bounds, status="local_candidates", global_certified=False. No candidate is certified global.

## Examples

### Basic examples

```python
multistart_minimum(x*x,x,bounds=[(-1,1)],starts=2,seed=1).status
```
```text
= local_candidates
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `status` | str | `'local_candidates'` |  |
| `global_certified` | bool | `False` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)

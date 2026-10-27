# WitnessResult

> `WitnessResult`  
> Exact witnesses and explicit search completion evidence.

*Module:* `wolfsymb`

## Details

- Fields: witnesses, status, exhaustive, candidates_checked, bounds, domain. Exhaustion is bounded/domain-specific, never global Diophantine nonexistence.

## Examples

### Basic examples

```python
find_instance(eq(x*x,2),x,domain="integers",bounds=[(-3,3)]).status
```
```text
= exhausted
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)

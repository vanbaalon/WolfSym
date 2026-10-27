# multistart_minimum

> `multistart_minimum(objective, variables, *, bounds, starts, seed, **options)`  
> Run reproducible local searches and return labeled candidates.

*Module:* `wolfsymb`

## Details

- Finite bounds, explicit integer seed and 1..10000 starts are mandatory. Random starts use exact dyadic fractions from a private Python Random generator; other options pass to find_minimum. starts times max_iterations is the local iteration budget.
- best is the lowest-value converged candidate or None. Candidates retain all local reports; unresolved stability is not silently upgraded. Identical environment/options/seed reproduce starts; backend results may vary across versions. No global lower bound is computed.
- NMinimize compatibility is deliberately rejected. The script multistartMinimum(objective,variables,bounds,starts,seed) returns a labeled result and is not a drop-in global optimizer.

## Examples

### Basic examples

```python
r=multistart_minimum((x*x-1)**2,x,bounds=[(-2,2)],starts=3,seed=7)
r.best is not None,r.global_certified
```
```text
= (True, False)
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

# find_instance

> `find_instance(condition, variables, *, domain="reals", bounds=None, count=1, parameters=None, excluded=(), max_candidates=100000, time_limit=None)`  
> Return exact witnesses with explicit exhaustion and budget status.

*Module:* `wolfsymb`

## Details

- One real variable uses the exact sign chart. Put real bounds in the predicate; time_limit is unsupported for real root isolation. Finite isolated solution sets can exhaust; intervals supply distinct deterministic algebraic interior points.
- Integer searches require one inclusive integer (lower,upper) pair per distinct variable. Rational polynomial predicates are checked exactly in lexicographic order after positive common-denominator normalization. A streaming counter avoids allocating enormous ranges.
- found means the requested count was reached; exhausted proves no further witnesses only inside the declared domain/bounds. candidate_limit and time_limit preserve partial witnesses without a nonexistence claim. time_limit covers enumeration, not symbolic preparation. Cooperative abort propagates.
- Converted FindInstance requires explicit Reals or Integers. The integer adapter infers only explicit conjunctive integer variable bounds; unsupported bounds and stopped searches raise, rather than returning an apparently exhaustive empty list.

## Examples

### Basic examples

```python
r=find_instance(eq(x*x+y*y,5),[x,y],domain="integers",bounds=[(-3,3),(-3,3)],count=20)
r.status,len(r.witnesses),r.exhaustive
```
```text
= ('exhausted', 8, True)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `domain` |  | `'reals'` |  |
| `bounds` |  | `None` |  |
| `count` |  | `1` |  |
| `parameters` |  | `None` |  |
| `excluded` |  | `'()'` |  |
| `max_candidates` |  | `100000` |  |
| `time_limit` |  | `None` | seconds before the evaluation stops with `TimeBudgetExceeded` (None: no limit) |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)

# full_simplify

> `full_simplify(expr, assumptions=None, report=False, budget=None)`  
> refines, then searches with the full 400/96/100 profile.

*Module:* `wolfsymb`

## Details

- The full profile permits 400 expanded states, 96 candidates and 100 non-improving expansions; simplify defaults to 200/64/50.
- Refinement is accepted before the shortest-form search, even if it grows the expression. The search remains heuristic, not a guarantee of Mathematica parity or a global minimum.
- report=True retains the search trace, profile and contextual domain information. budget controls the existing hard time budget.

## Examples

### Basic examples

```python
full_simplify(sqrt(x*x), assumptions='x<0', report=True, budget=Budget(seconds=2))['value']
```
```text
= -x
```

```ws
fullSimplify(sqrt(x^2))
assuming(x < 0, fullSimplify(sqrt(x^2)))
```
```text
sqrt(x^2)
-x
```

### Applications

```python
full_simplify(sqrt((s-4*m*m)**2), 'm>0 && s>4*m^2')
```
```text
= s - 4 * m^2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |
| `budget` |  | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |

## Related functions

[`simplify`](simplify.md) · [`refine`](refine.md) · [`Assumptions`](Assumptions.md)

## Guides

[Assumptions and conditional calculation](guide-assumptions.md)

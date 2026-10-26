# hypergeom.fast.FastPlanCache

> `FastPlanCache(maxsize=4096)`  
> plans (parsed heads) for nearby evaluations; `evaluate(exprs)` groups the heads by kind and evaluates each group in one vectorised call.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- `plan(expr)` parses a head once (counted in `hits`/`misses`); `evaluate(exprs, **options)` groups heads with numeric arguments by (kind, p, q, regularized) and makes one vectorised hyper_fast call per group.

## Examples

### Basic examples

```python
cache = FastPlanCache(maxsize=100)
exprs = [hypergeometric2F1(rational(1, 3), rational(1, 2), rational(5, 4), rational(k, 10)) for k in range(1, 4)]
cache.evaluate(exprs + exprs).values, cache.hits, cache.misses
```
```text
= (array([1.01396401+0.j, 1.02936647+0.j, 1.04654526+0.j, 1.01396401+0.j,
       1.02936647+0.j, 1.04654526+0.j]), 3, 3)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `maxsize` | int | `4096` | the number of parsed heads kept (oldest dropped first; default 4096) |

## Related functions

[`hypergeom.fast.fast_evaluate_batch`](hypergeom.fast.fast_evaluate_batch.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)

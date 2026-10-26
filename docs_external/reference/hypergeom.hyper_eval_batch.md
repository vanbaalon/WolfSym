# hypergeom.hyper_eval_batch

> `hypergeom.hyper_eval_batch(exprs, digits=30, **options)`  
> hyper_eval of every expression with the plan cache on: nearby inputs with the same signature reuse the method of the first plan.

*Module:* `wolfsymb.hypergeom`

## Details

- The plan signature is the region of the argument, the integer-difference flags of the parameters and the options; a cached method is still executed and certified for each input (only the planning is skipped). Other options are passed to hyper_eval.
- For many double-precision values use the fast path instead (hypergeom.fast.hyper_fast, evaluate_batch).

## Examples

### Basic examples

```python
rs = hyper_eval_batch([hypergeometric2F1(R(1, 3) + R(k, 100), R(1, 2), R(3, 4), 3) for k in range(5)], digits=20)
[r.plan.cached for r in rs], rs[0].value
```
```text
= ([False, True, True, True, True], Ball(real='0.688224417427275251183414', imag='-0.6316612795255815730117405', radius=1.01e-25, certified=True))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`hyper_eval`](hyper_eval.md) · [`hypergeom.hyper_plan`](hypergeom.hyper_plan.md) · [`hypergeom.fast.fast_evaluate_batch`](hypergeom.fast.fast_evaluate_batch.md) · [`evaluate_batch`](evaluate_batch.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)

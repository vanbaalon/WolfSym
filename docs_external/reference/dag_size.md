# dag_size

> `dag_size(expr)`  
> the number of distinct subexpressions of expr.

*Module:* `wolfsymb.toradicals`

## Details

- `leaf_count` counts the expanded tree, so shared subexpressions count once per occurrence there and once here; `to_radicals` bounds results by `dag_size`.

## Examples

### Basic examples

```python
e = parse('sqrt(2 + sqrt(3)) + 1/sqrt(2 + sqrt(3))')
leaf_count(e), dag_size(e)
```
```text
= (23, 9)
```

## Returns

integer: the size of expr as the hash-consed DAG the kernel stores

## Related functions

[`to_radicals`](to_radicals.md) · [`leaf_count`](leaf_count.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)

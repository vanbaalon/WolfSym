# measure

> `measure(e, name)`  
> a complexity measure of e: `"leaf_count"` (default), `"tree_size"`, `"dag_size"`, `"term_count"` or `"depth"`.

*Module:* `wolfsymb`

## Details

- `leaf_count` is Mathematica's `LeafCount` of the held FullForm (see `leaf_count`); `tree_size` counts nodes of the expression tree, `dag_size` counts distinct nodes (shared subexpressions once), `term_count` the terms of the top-level sum, `depth` the nesting depth.
- Returned as a float; these are the costs minimised by `simplify`.

## Examples

### Basic examples

```python
e = (x + 1)**2/(x - 1)
[measure(e, m) for m in ['leaf_count', 'tree_size', 'dag_size', 'term_count', 'depth']]
```
```text
= [11.0, 9.0, 8.0, 1.0, 3.0]
```

### Properties and relations

```python
measure((x + 1)**2) == leaf_count((x + 1)**2)
```
```text
= True
```

## Related functions

[`simplify`](simplify.md) · [`leaf_count`](leaf_count.md) · [`stats`](stats.md) · [`poly_info`](poly_info.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)

# stats

> `stats(e)`  
> structural statistics of `e` from one traversal, without rendering it.

*Module:* `wolfsymb`

## Details

- Keys: `unique_nodes`, `tree_size`, `depth`, `term_count`, `leaf_count`, `rational_in_symbols`, `polynomial`, `gaussian` (a non-real number occurs), `max_coefficient_bits`, `symbols` (count) and `calls` (count of distinct calls).
- Designed as features for search and learning tools (see `simplify`), and as a cheap size check.

## Examples

### Basic examples

```python
stats(expand((x + y + 1)**4))
```
```text
= {'unique_nodes': 18, 'tree_size': 51.0, 'depth': 3, 'term_count': 15, 'leaf_count': 70, 'rational_in_symbols': True, 'polynomial': True, 'gaussian': False, 'max_coefficient_bits': 4, 'symbols': 2, 'calls': 0}
```

```python
stats(sin(x)/(1 + I*x))['gaussian']
```
```text
= True
```

### Applications

Sizes of a DAG whose tree would never fit in memory:


```python
e = x
for k in range(40):
    e = sin(e) + cos(e)
s = stats(e)
s['unique_nodes'], s['tree_size'], s['leaf_count']
```
```text
= (121, 4398046511101.0, 4398046511101)
```

## Related functions

[`describe`](describe.md) · [`leaf_count`](leaf_count.md) · [`poly_info`](poly_info.md) · [`digest`](digest.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

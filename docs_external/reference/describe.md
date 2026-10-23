# describe

> `describe(e)`  
> a compact summary of `e` as a dict, instead of the full expression.

*Module:* `wolfsymb`

## Details

- Keys: `kind`, `terms` (top-level term count), `free_symbols` (names), `functions` (head names), `unique_nodes` (DAG size), `tree_size` (size with sharing expanded, a float since it can be astronomically large), `depth`, `rational_in_symbols`, `context` (its id) and `preview` (the Surface text, cut at 200 characters).
- Use it to inspect large results without printing them; `stats` gives numeric statistics only.

## Examples

### Basic examples

```python
describe((x + 1)**3 + sin(y))
```
```text
= {'kind': 'add', 'terms': 2, 'free_symbols': ['x', 'y'], 'functions': ['sin'], 'unique_nodes': 7, 'tree_size': 7.0, 'depth': 3, 'rational_in_symbols': False, 'context': 'ctx:e603fb8652fd524e', 'preview': '(x + 1)^3 + sin(y)'}
```

### Applications

A DAG with heavy sharing: small unique_nodes, large tree_size


```python
e = x
for k in range(10):
    e = sin(e) + cos(e)
d = describe(e)
d['unique_nodes'], d['tree_size'], d['depth'], len(d['preview'])
```
```text
= (31, 4093.0, 20, 200)
```

### Possible issues

The preview is cut at 200 characters, but it is cut from the full Surface text, so describe costs time proportional to the tree size. For expressions with heavy sharing (tree_size far above unique_nodes) use stats, which never renders text.


## Related functions

[`stats`](stats.md) · [`terms`](terms.md) · [`term_count`](term_count.md) · [`leaf_count`](leaf_count.md) · [`free_symbols`](free_symbols.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

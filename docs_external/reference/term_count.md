# term_count

> `term_count(e)`  
> the number of top-level terms of a sum (1 for anything else), in O(1).

*Module:* `wolfsymb`

## Details

- The numeric constant of a sum counts as a term. Mathematica: `Length[e]` for a `Plus`.

## Examples

### Basic examples

```python
term_count(expand((x + y + 1)**10))
```
```text
= 66
```

```python
term_count(x*y), term_count(x + 1)
```
```text
= (1, 2)
```

## Related functions

[`terms`](terms.md) · [`leaf_count`](leaf_count.md) · [`stats`](stats.md) · [`describe`](describe.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

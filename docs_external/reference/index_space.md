# index_space

> `index_space(name, dim=None, metric="g")`  
> an index space with a dimension and a symmetric metric (`metric=None`: no metric).

*Module:* `wolfsymb.tensor`

## Details

- `L.indices("a b c")` returns index labels; `-a` is the lowered index.
- `L.metric` is the metric head (symmetric, 2 slots) and `L.delta` the Kronecker delta; both are contracted by `canonicalize_indices`, and their traces give `dim`.
- With a metric, a dummy pair may be raised and lowered together (T^a S_a = T_a S^a).

## Examples

### Basic examples

```python
L
```
```text
= IndexSpace('L', dim=D)
```

```python
canonicalize_indices(g(a, b) * T(-b, c))
```
```text
= T(a, c)
```

```python
canonicalize_indices(L.delta(a, -a))
```
```text
= (D)
```

## Related functions

[`tensor_head`](tensor_head.md) · [`canonicalize_indices`](canonicalize_indices.md)

## Guides

[Indexed tensors](guide-tensors.md)

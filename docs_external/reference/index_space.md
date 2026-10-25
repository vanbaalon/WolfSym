# index_space

> `index_space(name, dim=None, metric="g")`  
> an index space with a dimension and a symmetric metric (`metric=None`: no metric).

*Module:* `wolfsymb.tensor`

## Details

- `L.indices("a b c")` returns index labels; `-a` is the lowered index.
- `L.subspace(name, dim)` is a subspace sharing the metric and delta: its indices fill slots of `L` and contract with indices of `L` (the sum then runs over the subspace), the delta between disjoint subspaces is zero, and a delta that would put an index of `L` into a subspace slot stays as a projector.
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

### Scope

```python
# occupied and virtual subspaces
o = L.subspace('o', symbol('No'))
v = L.subspace('v', symbol('Nv'))
i, j = o.indices('i j')
A = v.indices('A')
canonicalize_indices(L.delta(i, -A)), canonicalize_indices(L.delta(i, -i))
```
```text
= (0, (No))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `dim` |  | `None` | Dimension of the index space, an integer or a symbolic expression (default None, meaning unspecified); an integer dimension enables the dimension-dependent identities in tensor_reduce and tensor_basis. |
| `metric` | str \| None | `'g'` | Name of the metric tensor head of the space (default 'g'); None creates a space without a metric, so indices cannot be raised or lowered. |

## Related functions

[`tensor_head`](tensor_head.md) · [`canonicalize_indices`](canonicalize_indices.md)

## Guides

[Indexed tensors](guide-tensors.md)

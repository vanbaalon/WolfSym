# tensor_components

> `tensor_components(expr, arrays, dim, metric=None)`  
> numeric components of an expression from component arrays of its heads.

*Module:* `wolfsymb.tensor`

## Details

- `arrays` maps head names to nested lists of rationals; `metric` is a dim × dim matrix (its inverse is used for two upper indices). Returns a dict from free-index values (in the order of `expr.free`) to numbers.
- Used to check canonical forms against random tensors that respect the declared symmetries.

## Examples

### Basic examples

```python
tensor_components(V(a) * V(-a), {'V': [1, 2, 3]}, 3, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
```
```text
= {(): Fraction(14, 1)}
```

### Options

```python
L = index_space('L', dim=3)
V = tensor_head('V', [L])
a = L.indices('a')
tensor_components(V(a) * V(-a), {'V': [1, 2, 3]}, 3, metric=[[1, 0, 0], [0, 1, 0], [0, 0, 1]])
```
```text
= {(): Fraction(14, 1)}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `metric` |  | `None` | Numeric components of a tensor expression in dimension ``dim``: ``arrays`` maps head names to nested lists indexed by slot values 0..dim-1 (with all indices up as declared by the slots' variance in the expression: the arrays are the components with the variance used); ``metric`` is a dim x dim matrix (with its inverse taken for upper metric indices). Returns a dict from free-index values (in the order of ``expr.free``) to numbers. |

## Related functions

[`canonicalize_indices`](canonicalize_indices.md)

## Guides

[Indexed tensors](guide-tensors.md)

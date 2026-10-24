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

## Related functions

[`canonicalize_indices`](canonicalize_indices.md)

## Guides

[Indexed tensors](guide-tensors.md)

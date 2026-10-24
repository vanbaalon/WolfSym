# TensorExpr

> `T + U, c*T, T*U`  
> sums (equal free indices), scalar multiples and products (repeated labels contract).
>
> `T.free, T.is_zero(), T == U`  
> free indices, the zero test and equality after canonicalisation.

*Module:* `wolfsymb.tensor`

## Details

- A label occurring twice in a product must occur once up and once down (a dummy); more than twice raises.
- Adding expressions with different free indices raises; a zero keeps its free-index signature (typed zero). Only a literal 0 may be added to an expression with free indices.

## Examples

### Basic examples

```python
x = V(a) * V(b) * T(-b, -a)
x == V(c) * V(d) * T(-c, -d)
```
```text
= True
```

```python
(R(a, b, c, d) - R(a, b, c, d)).free
```
```text
= (a, b, c, d)
```

### Possible issues

```python
# raises: different free indices
T(a, b) + T(a, c)
```
```text
! UnsupportedDomainError: tensor sum: free indices (a, b) and (a, c)
```

## Related functions

[`canonicalize_indices`](canonicalize_indices.md) · [`tensor_head`](tensor_head.md)

## Guides

[Indexed tensors](guide-tensors.md)

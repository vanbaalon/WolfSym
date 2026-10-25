# symmetric

> `symmetric(n, slots=None)`  
> generators of total symmetry in the given slots (all n by default).

*Module:* `wolfsymb.tensor`

## Examples

### Basic examples

```python
canonicalize_indices(S(a, b) - S(b, a))
```
```text
= 0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `slots` |  | `None` | Zero-based positions among the n slots that are symmetrised (default None, meaning all n); the remaining slots are left untouched. |

## Related functions

[`antisymmetric`](antisymmetric.md) · [`tensor_head`](tensor_head.md)

## Guides

[Indexed tensors](guide-tensors.md)

# antisymmetric

> `antisymmetric(n, slots=None)`  
> generators of total antisymmetry in the given slots (all n by default).

*Module:* `wolfsymb.tensor`

## Examples

### Basic examples

```python
(A(a, b) * S(-a, -b)).is_zero()
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `slots` |  | `None` | Zero-based positions among the n slots that are antisymmetrised (default None, meaning all n); the remaining slots are left untouched. |

## Related functions

[`symmetric`](symmetric.md) · [`tensor_head`](tensor_head.md)

## Guides

[Indexed tensors](guide-tensors.md)

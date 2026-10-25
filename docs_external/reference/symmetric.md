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

### Options

```python
symmetric(3, slots=(1, 2))
```
```text
= ('generators', 3, [((0, 2, 1), 1)])
```

### Scripts

```ws
L := indexSpace("L", 3)
indices(L, a, b)
S := tensorHead("S", {L, L}, symmetric(2))
canonicalize(S(a, b) - S(b, a))
```
```text
0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `slots` |  | `None` | Zero-based positions among the n slots that are symmetrised (default None, meaning all n); the remaining slots are left untouched. |

## Related functions

[`antisymmetric`](antisymmetric.md) · [`tensor_head`](tensor_head.md)

## Guides

[Indexed tensors](guide-tensors.md)

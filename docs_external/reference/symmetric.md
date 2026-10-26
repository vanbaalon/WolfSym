# symmetric

> `symmetric(n, slots=None)`  
> generators of total symmetry in the given slots (all n by default).

*Module:* `wolfsymb.tensor`

## Details

- Slots are zero-based positions among the n slots of a tensor head; the generators (transpositions of neighbouring slots) are passed as the `symmetry` of `tensor_head`.
- `canonicalize_indices` then sorts the symmetric slots.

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

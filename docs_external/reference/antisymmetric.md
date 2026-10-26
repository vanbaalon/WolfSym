# antisymmetric

> `antisymmetric(n, slots=None)`  
> generators of total antisymmetry in the given slots (all n by default).

*Module:* `wolfsymb.tensor`

## Details

- Slots are zero-based positions among the n slots; each transposition of two of them changes the sign, so a term with two equal or contracted symmetric indices in those slots is zero.
- Pass the result as the `symmetry` of `tensor_head`.

## Examples

### Basic examples

```python
(A(a, b) * S(-a, -b)).is_zero()
```
```text
= True
```

### Options

```python
antisymmetric(3, slots=(0, 1))
```
```text
= ('generators', 3, [((1, 0, 2), -1)])
```

### Scripts

```ws
L := indexSpace("L", 3)
indices(L, a, b)
A := tensorHead("A", {L, L}, antisymmetric(2))
S := tensorHead("S", {L, L}, symmetric(2))
canonicalize(A(a, b) S(-a, -b))
```
```text
0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `slots` |  | `None` | Zero-based positions among the n slots that are antisymmetrised (default None, meaning all n); the remaining slots are left untouched. |

## Related functions

[`symmetric`](symmetric.md) · [`tensor_head`](tensor_head.md)

## Guides

[Indexed tensors](guide-tensors.md)

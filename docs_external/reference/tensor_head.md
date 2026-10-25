# tensor_head

> `tensor_head(name, slots, symmetry=None)`  
> a tensor head with slots in index spaces and a mono-term symmetry.

*Module:* `wolfsymb.tensor`

## Details

- `symmetry` comes from `symmetric(n)`, `antisymmetric(n)`, `riemann_symmetry()` or is given as ("generators", n, [(permutation, sign), ...]) where new slot i takes old slot permutation[i].
- Calling the head with indices gives a `TensorExpr`; each index must lie in the slot's space.

## Examples

### Basic examples

```python
R(a, b, c, d)
```
```text
= R(a, b, c, d)
```

```python
canonicalize_indices(A(b, a))
```
```text
= -A(a, b)
```

### Options

```python
L = index_space('L', dim=4)
Riem = tensor_head('Riem', [L] * 4, symmetry=riemann_symmetry(), identities=[cyclic_identity()])
Riem
```
```text
= TensorHead('Riem', ['L', 'L', 'L', 'L'])
```

### Scripts

```ws
L := indexSpace("L", 3)
indices(L, a, b)
T := tensorHead("T", {L, L}, symmetric(2))
canonicalize(T(a, b) - T(b, a))
```
```text
0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `symmetry` |  | `None` | A tensor head: slots in index spaces, a mono-term ``symmetry`` and linear multi-term ``identities`` (lists of (coefficient, permutation); see ``cyclic_identity``). |
| `identities` |  | `'()'` | A tensor head: slots in index spaces, a mono-term ``symmetry`` and linear multi-term ``identities`` (lists of (coefficient, permutation); see ``cyclic_identity``). |

## Related functions

[`symmetric`](symmetric.md) · [`antisymmetric`](antisymmetric.md) · [`riemann_symmetry`](riemann_symmetry.md) · [`TensorExpr`](TensorExpr.md)

## Guides

[Indexed tensors](guide-tensors.md)

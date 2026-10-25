# riemann_symmetry

> `riemann_symmetry()`  
> the mono-term symmetries R_abcd = −R_bacd = −R_abdc = R_cdab.

*Module:* `wolfsymb.tensor`

## Details

- The cyclic (first Bianchi) identity is a multi-term identity and is not applied here.

## Examples

### Basic examples

```python
canonicalize_indices(R(a, b, c, d) - R(c, d, a, b))
```
```text
= 0
```

```python
(R(a, -a, b, c)).is_zero()
```
```text
= True
```

### Scripts

```ws
L := indexSpace("L", 4)
indices(L, a, b, c, d)
R := tensorHead("R", {L, L, L, L}, riemannSymmetry())
canonicalize(R(a, b, c, d) - R(c, d, a, b))
```
```text
0
```

## Related functions

[`tensor_head`](tensor_head.md)

## Guides

[Indexed tensors](guide-tensors.md)

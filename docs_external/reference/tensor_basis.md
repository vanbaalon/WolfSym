# tensor_basis

> `tensor_basis(heads, free=())`  
> independent contractions of a product of heads modulo the declared identities.
>
> `tensor_basis([heads1, heads2, ...], free=())`  
> the same for a sector of several products (weight-graded).
>
> `tensor_basis(R, weight=w)`  
> scalars of weight w in the curvature R and its covariant derivatives (R = 2, ∇ = 1).

*Module:* `wolfsymb.tensor`

## Details

- Every slot is contracted except the `free` indices. The canonical monomials are enumerated by orderly generation: each step contracts (or assigns a free index to) the first open slot of a canonical partial monomial, with open slots treated as interchangeable, so each class is produced once without listing all (2n − 1)!! pairings.
- The sector is closed under the identities and reduced as in `tensor_reduce`; the basis is the set of monomials without a pivot (the smallest in canonical order are kept).
- Reproduced (PLAN-V4 F1, F1b): 3, 8, 26 Riemann scalars of degree 2, 3, 4 in generic dimension, 6 and 13 in four dimensions; 17 scalars of weight 6 with derivatives (15 in four dimensions, 16 in five). The algebraic counts agree with the numeric rank of all contractions on random curvature tensors.

## Examples

### Basic examples

```python
Rm = riemann_tensor(L, 'Rm')
[len(tensor_basis([Rm] * k)) for k in (2, 3)]
```
```text
= [3, 8]
```

```python
tensor_basis(Rm, weight=4)
```
```text
= [∇∇Rm(d0, -d0, d1, d2, -d1, -d2), Rm(d0, d1, d2, d3) * Rm(-d0, -d1, -d2, -d3), Rm(d0, d1, -d0, d2) * Rm(-d1, d3, -d2, -d3), Rm(d0, d1, -d0, -d1) * Rm(d2, d3, -d2, -d3)]
```

### Scope

```python
# four dimensions: two cubic scalars are dependent
L4 = index_space('L4', dim=4)
len(tensor_basis([riemann_tensor(L4)] * 3))
```
```text
= 6
```

```python
# tensors with free indices
len(tensor_basis([Rm, Rm], free=(-a, -b)))
```
```text
= 4
```

### Options

```python
L4 = index_space('L4', dim=4)
R4 = riemann_tensor(L4)
(len(tensor_basis([R4] * 3, dimension_identities=True)), len(tensor_basis([R4] * 3, dimension_identities=False)))
```
```text
= (6, 8)
```

### Scripts

```ws
L := indexSpace("L", 4)
R := riemannTensor(L)
tensorBasis({R, R})
```
```text
{R(d0, d1, d2, d3) * R(-d0, -d1, -d2, -d3), R(d0, d1, -d0, d2) * R(-d1, d3, -d2, -d3), R(d0, d1, -d0, -d1) * R(d2, d3, -d2, -d3)}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `free` |  | `'()'` | A basis of the span of all contractions modulo the declared identities: ``products`` is a list of heads (one product) or a list of such lists (a weight-graded sector); every slot is contracted except the ``free`` indices. |
| `dimension_identities` | bool | `True` | When True (default) and the dimension of a space is an integer n, antisymmetrisations over n + 1 indices of equal variance are treated as zero, which removes dependent monomials; False uses only the declared symmetries and identities. |
| `weight` |  | `None` | With ``weight`` and a curvature head from ``riemann_tensor``, ``products`` is replaced by all products of covariant derivatives of it of that weight (R = 2, each nabla = 1). |

## Algorithms and credits

- Counts: S. A. Fulling, R. C. King, B. G. Wybourne and C. J. Cummins, *Normal forms for tensor polynomials: I. The Riemann tensor*, Class. Quantum Grav. 9 (1992) 1151–1197. Sectors and certificates: PLAN-V4 §3.12.

## Related functions

[`tensor_reduce`](tensor_reduce.md) · [`riemann_tensor`](riemann_tensor.md)

## Guides

[Indexed tensors](guide-tensors.md)

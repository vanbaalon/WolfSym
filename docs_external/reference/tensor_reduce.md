# tensor_reduce

> `tensor_reduce(expr)`  
> the normal form modulo the declared multi-term identities.
>
> `tensor_reduce(expr, return_basis=True)`  
> also the independent monomials of the closed sector.
>
> `tensor_reduce(expr, certify=True)`  
> {"value", "certificate", "trust"}: the normal form with a checked certificate.

*Module:* `wolfsymb.tensor`

## Details

- The monomials of `expr` (after `canonicalize_indices`) are closed under the identities of their heads (`tensor_head(..., identities=[cyclic_identity()])` for the Riemann tensor), the second Bianchi identity and the commutators of covariant derivatives (heads made by `covariant_derivative` from `riemann_tensor`; sectors are graded by weight, R = 2 and each ∇ = 1) and, for an integer dimension n, under antisymmetrisation over n + 1 indices of equal variance, which vanishes in dimension n (`dimension_identities=False` turns this off). Each instance is a linear relation among canonical monomials.
- The relations are put in reduced echelon form, larger monomials eliminated first; the normal form is the unique combination of the remaining monomials, so two expressions agree modulo the identities exactly when their normal forms do (a decision procedure within the sector).
- With `certify=True` the elimination is replayed as a certificate: identity instances (monomial and descriptor) with coefficients such that expr − value = Σ cᵢ instanceᵢ, checked by `check_certificate` before it is returned.
- Counts reproduced: 3 quadratic and 8 cubic Riemann scalars in generic dimension, 6 cubic in four dimensions; the Gauss–Bonnet (Lanczos) tensor vanishes in D = 4 and not in symbolic D.

## Examples

### Basic examples

```python
tensor_reduce(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c))
```
```text
= 0
```

```python
nf, basis = tensor_reduce(R(a, b, c, d) * R(-a, -c, -b, -d), return_basis=True)
nf
```
```text
= (1/2) * R(d0, d1, d2, d3) * R(-d0, -d1, -d2, -d3)
```

### Options

```python
tensor_reduce(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c), certify=True)
```
```text
= {'value': 0, 'certificate': [(1, ((TensorHead('R', ['L', 'L', 'L', 'L']), (a, d, b, c)),), ('identity', 0, 0))], 'trust': 'certified'}
```

```python
tensor_reduce(R(a, b, c, d) * R(-a, -b, -c, -d), dimension_identities=False)
```
```text
= R(d0, d1, d2, d3) * R(-d0, -d1, -d2, -d3)
```

### Applications

In three dimensions the Weyl tensor vanishes: Riem^2 - 4 Ric^2 + R^2 = 0


```python
L3 = index_space('L3', dim=3)
p, q, r, s = L3.indices('p q r s')
R3 = tensor_head('R3', [L3] * 4, riemann_symmetry(), identities=[cyclic_identity()])
tensor_reduce(R3(p, q, r, s) * R3(-p, -q, -r, -s) - 4 * R3(r, p, -r, q) * R3(s, -p, -s, -q)
              + R3(p, q, -p, -q) * R3(r, s, -r, -s))
```
```text
= 0
```

### Scripts

```ws
L := indexSpace("L", 4)
indices(L, a, b, c, d)
R := tensorHead("R", {L, L, L, L}, riemannSymmetry())
tensorReduce(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c))
```
```text
R(a, d, b, c) - R(a, c, b, d) + R(a, b, c, d)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `dimension_identities` | bool | `True` | the cyclic identity of the Riemann tensor), under the second Bianchi identity and the commutators of covariant derivatives (heads made by ``covariant_derivative`` from ``riemann_tensor``), and, when the dimension of a space is an integer n and ``dimension_identities`` is set, under antisymmetrisation over n + 1 indices of equal variance (vanishing in dimension n). |
| `return_basis` | bool | `False` | The relations are reduced to echelon form with larger canonical monomials eliminated first; the result is the unique normal form in the remaining monomials, so two expressions agree modulo the identities exactly when their normal forms do. With ``return_basis`` also the list of independent monomials of the closed sector; with ``certify`` a dict {"value", "certificate", "trust"} whose certificate (instances with coefficients, expr - value = sum c_i instance_i) has been checked by ``check_certificate``. |
| `certify` | bool | `False` | The relations are reduced to echelon form with larger canonical monomials eliminated first; the result is the unique normal form in the remaining monomials, so two expressions agree modulo the identities exactly when their normal forms do. With ``return_basis`` also the list of independent monomials of the closed sector; with ``certify`` a dict {"value", "certificate", "trust"} whose certificate (instances with coefficients, expr - value = sum c_i instance_i) has been checked by ``check_certificate``. |

## Algorithms and credits

- Sectors and the elimination order: PLAN-V4 §3.12. Invariant counts: S. A. Fulling, R. C. King, B. G. Wybourne and C. J. Cummins, *Normal forms for tensor polynomials: I. The Riemann tensor*, Class. Quantum Grav. 9 (1992) 1151–1197.

## Related functions

[`canonicalize_indices`](canonicalize_indices.md) · [`cyclic_identity`](cyclic_identity.md) · [`check_certificate`](check_certificate.md) · [`tensor_basis`](tensor_basis.md) · [`tensor_equal`](tensor_equal.md)

## Guides

[Indexed tensors](guide-tensors.md)

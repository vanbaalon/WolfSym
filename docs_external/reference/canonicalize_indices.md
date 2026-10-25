# canonicalize_indices

> `canonicalize_indices(expr)`  
> the canonical form of a tensor expression.

*Module:* `wolfsymb.tensor`

## Details

- Per term: metrics and deltas are contracted (traces give the dimension), then the term is brought to its least representative under slot symmetries, permutations of equal heads and dummy renaming (dummies become d0, d1, …). Equal terms are collected and terms equal to their own negative dropped.
- Two expressions are equal modulo these symmetries exactly when their canonical forms coincide.
- Multi-term identities (cyclic, dimension-dependent) are not applied here: R_abcd R^abcd and R_abcd R^acbd stay distinct; `tensor_reduce` relates them.

## Examples

### Basic examples

```python
canonicalize_indices(R(a, b, c, d) * R(-c, -d, -a, -b))
```
```text
= R(d0, d1, d2, d3) * R(-d0, -d1, -d2, -d3)
```

```python
canonicalize_indices(R(a, b, c, d) + R(b, a, c, d))
```
```text
= 0
```

### Applications

The four quadratic Riemann scalars before the cyclic identity:


```python
[canonicalize_indices(x) for x in (R(a, b, -a, -b) * R(c, d, -c, -d), R(a, b, -a, c) * R(-b, d, -c, -d),
    R(a, b, c, d) * R(-a, -b, -c, -d), R(a, b, c, d) * R(-a, -c, -b, -d))]
```
```text
= [R(d0, d1, -d0, -d1) * R(d2, d3, -d2, -d3), R(d0, d1, -d0, d2) * R(-d1, d3, -d2, -d3), R(d0, d1, d2, d3) * R(-d0, -d1, -d2, -d3), R(d0, d1, d2, d3) * R(-d0, -d2, -d1, -d3)]
```

### Scripts

```ws
L := indexSpace("L", 4)
indices(L, a, b, c, d)
R := tensorHead("R", {L, L, L, L}, riemannSymmetry())
canonicalize(R(a, b, c, d) + R(b, a, c, d))
canonicalize(R(a, b, c, d) R(-c, -d, -a, -b))
```
```text
0
R(d0, d1, d2, d3) * R(-d0, -d1, -d2, -d3)
```

## Algorithms and credits

- **Canonical form:** branch and bound for the lexicographically least representative under slot symmetries
  (each head's group closed from its generators, with signs), permutations of factors with the same head and dummy
  renaming in order of first appearance; ties are kept until they separate, and two least forms of opposite sign prove
  the term zero. The double-coset problem is the one solved by the Butler–Portugal algorithm (R. Portugal, *An
  algorithm to simplify tensor expressions*, Comput. Phys. Commun. 115 (1998) 215–230; L. R. U. Manssur, R. Portugal
  and B. F. Svaiter, *Group-theoretic approach for symbolic tensor manipulation*, Int. J. Mod. Phys. C 13 (2002)
  859–879).

## Related functions

[`TensorExpr`](TensorExpr.md) · [`tensor_reduce`](tensor_reduce.md) · [`tensor_components`](tensor_components.md)

## Guides

[Indexed tensors](guide-tensors.md)

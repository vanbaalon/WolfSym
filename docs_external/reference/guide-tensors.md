# Indexed tensors

Indexed tensors with dummy indices: index spaces with a dimension and a metric, tensor heads with
mono-term slot symmetries (symmetric, antisymmetric, Riemann), contractions, typed zero, metric and
Kronecker-delta contraction, and canonical forms under slot symmetries, factor permutations and dummy
renaming (canonicalize_indices; PLAN-V4 level L1), and normal forms modulo multi-term identities: the
cyclic (first Bianchi) identity, user identities, the second Bianchi identity and commutators of covariant
derivatives (weight-graded sectors) and, in integer dimension, dimension-dependent identities
(tensor_reduce; level L2, a decision procedure within a sector, with checkable certificates). Bases of
all contractions (tensor_basis) reproduce the FKWC counts; subspaces and the Levi-Civita tensor are
supported.

## Spaces, indices and heads

- [`index_space`](index_space.md) — an index space with a dimension and a symmetric metric (`metric=None`: no metric).
- [`tensor_head`](tensor_head.md) — a tensor head with slots in index spaces and a mono-term symmetry.
- [`symmetric`](symmetric.md) — generators of total symmetry in the given slots (all n by default).
- [`antisymmetric`](antisymmetric.md) — generators of total antisymmetry in the given slots (all n by default).
- [`riemann_symmetry`](riemann_symmetry.md) — the mono-term symmetries R_abcd = −R_bacd = −R_abdc = R_cdab.

## Expressions and canonical forms

- [`TensorExpr`](TensorExpr.md) — sums (equal free indices), scalar multiples and products (repeated labels contract).
- [`canonicalize_indices`](canonicalize_indices.md) — the canonical form of a tensor expression.
- [`tensor_components`](tensor_components.md) — numeric components of an expression from component arrays of its heads.

## Multi-term identities

- [`tensor_reduce`](tensor_reduce.md) — the normal form modulo the declared multi-term identities.
- [`cyclic_identity`](cyclic_identity.md) — the first Bianchi identity R_abcd + R_acdb + R_adbc = 0, for tensor_head(..., identities=[...]).
- [`check_certificate`](check_certificate.md) — True when expr − value is the certified combination of identity instances.
- [`tensor_equal`](tensor_equal.md) — a = b decided with evidence: a checked certificate (True), a numeric witness (False), or None.
- [`tensor_witness`](tensor_witness.md) — exact component arrays and a nonzero component disproving expr = 0, or None.

## Curvature and bases

- [`riemann_tensor`](riemann_tensor.md) — the Riemann tensor of the Levi-Civita connection of a space with a metric.
- [`covariant_derivative`](covariant_derivative.md) — ∇_index expr for the Levi-Civita connection (Leibniz rule).
- [`tensor_basis`](tensor_basis.md) — independent contractions of a product of heads modulo the declared identities.

## Levi-Civita tensor

- [`levi_civita`](levi_civita.md) — the Levi-Civita tensor of a space with an integer dimension and a metric.

## Tutorial

```python
from wolfsymb import symbol
from wolfsymb.tensor import *
L = index_space("L", dim=symbol("D"))                 # metric g, Kronecker delta
a, b, c, d = L.indices("a b c d")                     # -a is the lowered index
R = tensor_head("R", [L] * 4, riemann_symmetry())
canonicalize_indices(R(a, b, c, d) + R(b, a, c, d))   # 0
R(a, b, c, d) * R(-c, -d, -a, -b) == R(a, b, c, d) * R(-a, -b, -c, -d)   # True
canonicalize_indices(L.metric(a, -a))                 # D

Rm = riemann_tensor(L)                                # first and second Bianchi, [nabla, nabla]
len(tensor_basis([Rm] * 3)), len(tensor_basis(Rm, weight=6))   # 8 and 17 (FKWC)
```

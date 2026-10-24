# Indexed tensors

Indexed tensors with dummy indices: index spaces with a dimension and a metric, tensor heads with
mono-term slot symmetries (symmetric, antisymmetric, Riemann), contractions, typed zero, metric and
Kronecker-delta contraction, and canonical forms under slot symmetries, factor permutations and dummy
renaming (canonicalize_indices; PLAN-V4 level L1). Multi-term identities (Bianchi, Schouten) are not
applied by this level.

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
```

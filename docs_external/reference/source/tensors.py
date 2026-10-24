"""Reference sources: indexed tensors (wolfsymb.tensor)."""

from build_reference import entry

G = ["tensors"]

SETUP = """from wolfsymb.tensor import *
L = index_space("L", dim=symbol("D"))
a, b, c, d, e, f = L.indices("a b c d e f")
R = tensor_head("R", [L] * 4, riemann_symmetry())
S = tensor_head("S", [L] * 2, symmetric(2))
A = tensor_head("A", [L] * 2, antisymmetric(2))
T = tensor_head("T", [L] * 2)
V = tensor_head("V", [L])
g = L.metric
"""

GUIDE = dict(
    name="tensors",
    title="Indexed tensors",
    summary="""
Indexed tensors with dummy indices: index spaces with a dimension and a metric, tensor heads with
mono-term slot symmetries (symmetric, antisymmetric, Riemann), contractions, typed zero, metric and
Kronecker-delta contraction, and canonical forms under slot symmetries, factor permutations and dummy
renaming (canonicalize_indices; PLAN-V4 level L1). Multi-term identities (Bianchi, Schouten) are not
applied by this level.
""",
    sections=[
        ("Spaces, indices and heads", ["index_space", "tensor_head", "symmetric", "antisymmetric", "riemann_symmetry"]),
        ("Expressions and canonical forms", ["TensorExpr", "canonicalize_indices", "tensor_components"]),
    ],
    tutorial="""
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
""",
)

ALG = """- **Canonical form:** branch and bound for the lexicographically least representative under slot symmetries
  (each head's group closed from its generators, with signs), permutations of factors with the same head and dummy
  renaming in order of first appearance; ties are kept until they separate, and two least forms of opposite sign prove
  the term zero. The double-coset problem is the one solved by the Butler–Portugal algorithm (R. Portugal, *An
  algorithm to simplify tensor expressions*, Comput. Phys. Commun. 115 (1998) 215–230; L. R. U. Manssur, R. Portugal
  and B. F. Svaiter, *Group-theoretic approach for symbolic tensor manipulation*, Int. J. Mod. Phys. C 13 (2002)
  859–879)."""

ENTRIES = [
    entry("index_space", [("index_space(name, dim=None, metric=\"g\")", "an index space with a dimension and a symmetric metric (`metric=None`: no metric).")],
          module="wolfsymb.tensor",
          details=["`L.indices(\"a b c\")` returns index labels; `-a` is the lowered index.",
                   "`L.metric` is the metric head (symmetric, 2 slots) and `L.delta` the Kronecker delta; both are contracted "
                   "by `canonicalize_indices`, and their traces give `dim`.",
                   "With a metric, a dummy pair may be raised and lowered together (T^a S_a = T_a S^a)."],
          setup=SETUP,
          examples={"Basic examples": ["L", "canonicalize_indices(g(a, b) * T(-b, c))", "canonicalize_indices(L.delta(a, -a))"]},
          related=["tensor_head", "canonicalize_indices"], guides=G),
    entry("tensor_head", [("tensor_head(name, slots, symmetry=None)", "a tensor head with slots in index spaces and a mono-term symmetry.")],
          module="wolfsymb.tensor",
          details=["`symmetry` comes from `symmetric(n)`, `antisymmetric(n)`, `riemann_symmetry()` or is given as "
                   "(\"generators\", n, [(permutation, sign), ...]) where new slot i takes old slot permutation[i].",
                   "Calling the head with indices gives a `TensorExpr`; each index must lie in the slot's space."],
          setup=SETUP,
          examples={"Basic examples": ["R(a, b, c, d)", "canonicalize_indices(A(b, a))"]},
          related=["symmetric", "antisymmetric", "riemann_symmetry", "TensorExpr"], guides=G),
    entry("symmetric", [("symmetric(n, slots=None)", "generators of total symmetry in the given slots (all n by default).")],
          module="wolfsymb.tensor", setup=SETUP,
          examples={"Basic examples": ["canonicalize_indices(S(a, b) - S(b, a))"]}, related=["antisymmetric", "tensor_head"], guides=G),
    entry("antisymmetric", [("antisymmetric(n, slots=None)", "generators of total antisymmetry in the given slots (all n by default).")],
          module="wolfsymb.tensor", setup=SETUP,
          examples={"Basic examples": ["(A(a, b) * S(-a, -b)).is_zero()"]}, related=["symmetric", "tensor_head"], guides=G),
    entry("riemann_symmetry", [("riemann_symmetry()", "the mono-term symmetries R_abcd = −R_bacd = −R_abdc = R_cdab.")],
          module="wolfsymb.tensor",
          details=["The cyclic (first Bianchi) identity is a multi-term identity and is not applied here."],
          setup=SETUP,
          examples={"Basic examples": ["canonicalize_indices(R(a, b, c, d) - R(c, d, a, b))", "(R(a, -a, b, c)).is_zero()"]},
          related=["tensor_head"], guides=G),
    entry("TensorExpr", [("T + U, c*T, T*U", "sums (equal free indices), scalar multiples and products (repeated labels contract)."),
                         ("T.free, T.is_zero(), T == U", "free indices, the zero test and equality after canonicalisation.")],
          module="wolfsymb.tensor",
          details=["A label occurring twice in a product must occur once up and once down (a dummy); more than twice raises.",
                   "Adding expressions with different free indices raises; a zero keeps its free-index signature (typed zero). "
                   "Only a literal 0 may be added to an expression with free indices."],
          setup=SETUP,
          examples={"Basic examples": ["x = V(a) * V(b) * T(-b, -a)\nx == V(c) * V(d) * T(-c, -d)", "(R(a, b, c, d) - R(a, b, c, d)).free"],
                    "Possible issues": ["# raises: different free indices\nT(a, b) + T(a, c)"]},
          related=["canonicalize_indices", "tensor_head"], guides=G),
    entry("canonicalize_indices", [("canonicalize_indices(expr)", "the canonical form of a tensor expression.")],
          module="wolfsymb.tensor",
          details=["Per term: metrics and deltas are contracted (traces give the dimension), then the term is brought to its "
                   "least representative under slot symmetries, permutations of equal heads and dummy renaming (dummies become "
                   "d0, d1, …). Equal terms are collected and terms equal to their own negative dropped.",
                   "Two expressions are equal modulo these symmetries exactly when their canonical forms coincide.",
                   "Multi-term identities (cyclic, Bianchi, Schouten, dimension-dependent) are not applied: R_abcd R^abcd and "
                   "R_abcd R^acbd stay distinct."],
          setup=SETUP,
          examples={"Basic examples": ["canonicalize_indices(R(a, b, c, d) * R(-c, -d, -a, -b))",
                                       "canonicalize_indices(R(a, b, c, d) + R(b, a, c, d))"],
                    "Applications": ["# The four quadratic Riemann scalars before the cyclic identity:",
                                     "[canonicalize_indices(x) for x in (R(a, b, -a, -b) * R(c, d, -c, -d), R(a, b, -a, c) * R(-b, d, -c, -d),\n"
                                     "    R(a, b, c, d) * R(-a, -b, -c, -d), R(a, b, c, d) * R(-a, -c, -b, -d))]"]},
          algorithms=ALG, related=["TensorExpr", "tensor_components"], guides=G),
    entry("tensor_components", [("tensor_components(expr, arrays, dim, metric=None)", "numeric components of an expression from component arrays of its heads.")],
          module="wolfsymb.tensor",
          details=["`arrays` maps head names to nested lists of rationals; `metric` is a dim × dim matrix (its inverse is used "
                   "for two upper indices). Returns a dict from free-index values (in the order of `expr.free`) to numbers.",
                   "Used to check canonical forms against random tensors that respect the declared symmetries."],
          setup=SETUP,
          examples={"Basic examples": ["tensor_components(V(a) * V(-a), {'V': [1, 2, 3]}, 3, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])"]},
          related=["canonicalize_indices"], guides=G),
]

"""Reference sources: indexed tensors (wolfsymb.tensor)."""

from build_reference import entry

G = ["tensors"]

SETUP = """from wolfsymb.tensor import *
L = index_space("L", dim=symbol("D"))
a, b, c, d, e, f = L.indices("a b c d e f")
R = tensor_head("R", [L] * 4, riemann_symmetry(), identities=[cyclic_identity()])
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
renaming (canonicalize_indices; PLAN-V4 level L1), and normal forms modulo multi-term identities: the
cyclic (first Bianchi) identity, user identities, the second Bianchi identity and commutators of covariant
derivatives (weight-graded sectors) and, in integer dimension, dimension-dependent identities
(tensor_reduce; level L2, a decision procedure within a sector, with checkable certificates). Bases of
all contractions (tensor_basis) reproduce the FKWC counts; subspaces and the Levi-Civita tensor are
supported.
""",
    sections=[
        ("Spaces, indices and heads", ["index_space", "tensor_head", "symmetric", "antisymmetric", "riemann_symmetry"]),
        ("Expressions and canonical forms", ["TensorExpr", "canonicalize_indices", "tensor_components"]),
        ("Multi-term identities", ["tensor_reduce", "cyclic_identity", "check_certificate", "tensor_equal",
                                   "tensor_witness"]),
        ("Curvature and bases", ["riemann_tensor", "covariant_derivative", "tensor_basis"]),
        ("Levi-Civita tensor", ["levi_civita"]),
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

Rm = riemann_tensor(L)                                # first and second Bianchi, [nabla, nabla]
len(tensor_basis([Rm] * 3)), len(tensor_basis(Rm, weight=6))   # 8 and 17 (FKWC)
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
                   "`L.subspace(name, dim)` is a subspace sharing the metric and delta: its indices fill slots of "
                   "`L` and contract with indices of `L` (the sum then runs over the subspace), the delta between "
                   "disjoint subspaces is zero, and a delta that would put an index of `L` into a subspace slot stays "
                   "as a projector.",
                   "`L.metric` is the metric head (symmetric, 2 slots) and `L.delta` the Kronecker delta; both are contracted "
                   "by `canonicalize_indices`, and their traces give `dim`.",
                   "With a metric, a dummy pair may be raised and lowered together (T^a S_a = T_a S^a)."],
          setup=SETUP,
          examples={"Basic examples": ["L", "canonicalize_indices(g(a, b) * T(-b, c))", "canonicalize_indices(L.delta(a, -a))"],
                    "Scope": ["# occupied and virtual subspaces\no = L.subspace('o', symbol('No'))\nv = L.subspace('v', symbol('Nv'))\n"
                              "i, j = o.indices('i j')\nA = v.indices('A')\n"
                              "canonicalize_indices(L.delta(i, -A)), canonicalize_indices(L.delta(i, -i))"]},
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
                   "Multi-term identities (cyclic, dimension-dependent) are not applied here: R_abcd R^abcd and R_abcd R^acbd "
                   "stay distinct; `tensor_reduce` relates them."],
          setup=SETUP,
          examples={"Basic examples": ["canonicalize_indices(R(a, b, c, d) * R(-c, -d, -a, -b))",
                                       "canonicalize_indices(R(a, b, c, d) + R(b, a, c, d))"],
                    "Applications": ["# The four quadratic Riemann scalars before the cyclic identity:",
                                     "[canonicalize_indices(x) for x in (R(a, b, -a, -b) * R(c, d, -c, -d), R(a, b, -a, c) * R(-b, d, -c, -d),\n"
                                     "    R(a, b, c, d) * R(-a, -b, -c, -d), R(a, b, c, d) * R(-a, -c, -b, -d))]"]},
          algorithms=ALG, related=["TensorExpr", "tensor_reduce", "tensor_components"], guides=G),
    entry("tensor_reduce", [("tensor_reduce(expr)", "the normal form modulo the declared multi-term identities."),
                            ("tensor_reduce(expr, return_basis=True)", "also the independent monomials of the closed sector."),
                            ("tensor_reduce(expr, certify=True)", "{\"value\", \"certificate\", \"trust\"}: the normal form with a checked certificate.")],
          module="wolfsymb.tensor",
          details=["The monomials of `expr` (after `canonicalize_indices`) are closed under the identities of their heads "
                   "(`tensor_head(..., identities=[cyclic_identity()])` for the Riemann tensor), the second Bianchi identity "
                   "and the commutators of covariant derivatives (heads made by `covariant_derivative` from `riemann_tensor`; "
                   "sectors are graded by weight, R = 2 and each ∇ = 1) and, for an integer "
                   "dimension n, under antisymmetrisation over n + 1 indices of equal variance, which vanishes in dimension n "
                   "(`dimension_identities=False` turns this off). Each instance is a linear relation among canonical "
                   "monomials.",
                   "The relations are put in reduced echelon form, larger monomials eliminated first; the normal form is the "
                   "unique combination of the remaining monomials, so two expressions agree modulo the identities exactly "
                   "when their normal forms do (a decision procedure within the sector).",
                   "With `certify=True` the elimination is replayed as a certificate: identity instances (monomial and "
                   "descriptor) with coefficients such that expr − value = Σ cᵢ instanceᵢ, checked by `check_certificate` "
                   "before it is returned.",
                   "Counts reproduced: 3 quadratic and 8 cubic Riemann scalars in generic dimension, 6 cubic in four "
                   "dimensions; the Gauss–Bonnet (Lanczos) tensor vanishes in D = 4 and not in symbolic D."],
          setup=SETUP,
          examples={"Basic examples": ["tensor_reduce(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c))",
                                       "nf, basis = tensor_reduce(R(a, b, c, d) * R(-a, -c, -b, -d), return_basis=True)\nnf"],
                    "Applications": ["# In three dimensions the Weyl tensor vanishes: Riem^2 - 4 Ric^2 + R^2 = 0",
                                     "L3 = index_space('L3', dim=3)\np, q, r, s = L3.indices('p q r s')\n"
                                     "R3 = tensor_head('R3', [L3] * 4, riemann_symmetry(), identities=[cyclic_identity()])\n"
                                     "tensor_reduce(R3(p, q, r, s) * R3(-p, -q, -r, -s) - 4 * R3(r, p, -r, q) * R3(s, -p, -s, -q)\n"
                                     "              + R3(p, q, -p, -q) * R3(r, s, -r, -s))"]},
          algorithms="- Sectors and the elimination order: PLAN-V4 §3.12. Invariant counts: S. A. Fulling, R. C. King, B. G. "
                     "Wybourne and C. J. Cummins, *Normal forms for tensor polynomials: I. The Riemann tensor*, Class. Quantum "
                     "Grav. 9 (1992) 1151–1197.",
          related=["canonicalize_indices", "cyclic_identity", "check_certificate", "tensor_basis", "tensor_equal"], guides=G),
    entry("tensor_equal", [("tensor_equal(a, b)", "a = b decided with evidence: a checked certificate (True), a numeric witness "
                                                   "(False), or None."),
                           ("tensor_equal(a)", "the same for a = 0.")],
          module="wolfsymb.tensor",
          details=["True: `tensor_reduce(a - b, certify=True)` is zero and its certificate (identity instances with "
                   "coefficients) has been checked. False: `tensor_witness` found exact component arrays that satisfy every "
                   "declared symmetry and identity and a nonzero component of a - b (PLAN-V4 §3.13). None: the normal form "
                   "is not zero but no witness was found, or the heads carry identities the sampler cannot satisfy; the "
                   "function never answers False without a witness.",
                   "For an integer dimension n the witness lives in dimension n; for a symbolic dimension it is searched in "
                   "2 … 7, and a nonzero component in any dimension disproves the identity for symbolic D.",
                   "Flagship F3: the Gauss–Bonnet (Lanczos) tensor is zero with a certificate in D = 2, 3, 4 (in D = 4 one "
                   "antisymmetrisation over five indices) and not zero in D = 5 and symbolic D, with a witness in dimension 5 "
                   "(tests/golden/test_flagship_f3.py)."],
          setup=SETUP,
          examples={"Basic examples": ["tensor_equal(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c))['equal']",
                                       "tensor_equal(T(a, b), T(b, a))['equal']",
                                       "# the Riemann square is twice the mixed contraction R_abcd R^acbd:",
                                       "tensor_equal(R(a, b, c, d) * R(-a, -b, -c, -d), 2 * R(a, b, c, d) * R(-a, -c, -b, -d))['equal']",
                                       "# but not the Ricci square: a witness in two dimensions",
                                       "r = tensor_equal(R(a, b, c, d) * R(-a, -b, -c, -d), R(e, a, -e, b) * R(f, -a, -f, -b))\n"
                                       "r['equal'], r['witness']['dimension']"]},
          related=["tensor_witness", "tensor_reduce", "check_certificate"], guides=G),
    entry("tensor_witness", [("tensor_witness(expr, dims=None, seed=0)", "exact component arrays and a nonzero component "
                                                                           "disproving expr = 0, or None.")],
          module="wolfsymb.tensor",
          details=["Riemann-type heads (Riemann symmetry with the cyclic identity) get random algebraic curvature tensors: sums "
                   "of Kulkarni–Nomizu products of random symmetric integer matrices, which have every Riemann symmetry and "
                   "satisfy the first Bianchi identity. Heads with mono-term symmetries only get random arrays averaged over "
                   "their symmetry group. Other multi-term identities have no sampler: the result is None.",
                   "The result {\"dimension\", \"component\", \"value\", \"seed\"} is reproducible from its seed; the "
                   "components are computed exactly (`tensor_components`, Euclidean metric)."],
          setup=SETUP,
          examples={"Basic examples": ["tensor_witness(R(a, b, c, d) * R(-a, -b, -c, -d))",
                                       "tensor_witness(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c)) is None"]},
          related=["tensor_equal", "tensor_components"], guides=G),
    entry("cyclic_identity", [("cyclic_identity()", "the first Bianchi identity R_abcd + R_acdb + R_adbc = 0, for tensor_head(..., identities=[...]).")],
          module="wolfsymb.tensor",
          details=["Identities are lists of (coefficient, permutation): Σ c_j T(idx[perm_j[0]], …) = 0. `tensor_reduce` applies "
                   "them; `canonicalize_indices` does not."],
          setup=SETUP,
          examples={"Basic examples": ["cyclic_identity()"]},
          related=["tensor_reduce", "riemann_symmetry"], guides=G),
    entry("tensor_components", [("tensor_components(expr, arrays, dim, metric=None)", "numeric components of an expression from component arrays of its heads.")],
          module="wolfsymb.tensor",
          details=["`arrays` maps head names to nested lists of rationals; `metric` is a dim × dim matrix (its inverse is used "
                   "for two upper indices). Returns a dict from free-index values (in the order of `expr.free`) to numbers.",
                   "Used to check canonical forms against random tensors that respect the declared symmetries."],
          setup=SETUP,
          examples={"Basic examples": ["tensor_components(V(a) * V(-a), {'V': [1, 2, 3]}, 3, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])"]},
          related=["canonicalize_indices"], guides=G),
    entry("check_certificate", [("check_certificate(expr, value, certificate)", "True when expr − value is the certified combination of identity instances.")],
          module="wolfsymb.tensor",
          details=["Each entry (c, monomial, descriptor) names an instance: (\"identity\", k, j) is the j-th declared identity of "
                   "factor k, (\"commutator\", k, i) the commutator of derivative slots i and i + 1, (\"dimension\", slots) an "
                   "antisymmetrisation over n + 1 slots. The checker confirms that the descriptor applies to the monomial, "
                   "regenerates the instance term by term and verifies the sum exactly with `canonicalize_indices`.",
                   "It does not use the elimination that produced the certificate (that runs partly in C++), only the instance "
                   "generator and the canonicaliser."],
          setup=SETUP,
          examples={"Basic examples": ["x = R(a, b, c, d) * R(-a, -c, -b, -d)\nres = tensor_reduce(x, certify=True)\nres['value']",
                                       "check_certificate(x, res['value'], res['certificate'])",
                                       "c0, m0, d0 = res['certificate'][0]\ncheck_certificate(x, res['value'], [(2 * c0, m0, d0)])"]},
          related=["tensor_reduce"], guides=G),
    entry("riemann_tensor", [("riemann_tensor(space, name=\"R\")", "the Riemann tensor of the Levi-Civita connection of a space with a metric.")],
          module="wolfsymb.tensor",
          details=["Riemann slot symmetries and the first Bianchi identity, plus, for heads made by `covariant_derivative`, the "
                   "second Bianchi identity ∇_[e R_ab]cd = 0 and the commutators "
                   "(∇_a∇_b − ∇_b∇_a) ω_c = R_abc^d ω_d (Wald's convention; upper indices get the opposite sign).",
                   "Registered as the curvature of the space: commutators of derivatives of any tensor of the space use it."],
          setup=SETUP,
          examples={"Basic examples": ["Rm = riemann_tensor(L, 'Rm')\ntensor_reduce(Rm(a, b, c, d) + Rm(a, c, d, b) + Rm(a, d, b, c))"],
                    "Applications": ["# the contracted Bianchi identity: nabla^a R_ab = (1/2) nabla_b R",
                                     "Rm = riemann_tensor(L, 'Rm')\nric = lambda i, j, k: Rm(k, i, -k, j)\n"
                                     "tensor_reduce(covariant_derivative(ric(a, -b, c), -a) - covariant_derivative(Rm(d, e, -d, -e), -b) / 2)"]},
          related=["covariant_derivative", "tensor_basis", "tensor_reduce"], guides=G),
    entry("covariant_derivative", [("covariant_derivative(expr, index)", "∇_index expr for the Levi-Civita connection (Leibniz rule).")],
          module="wolfsymb.tensor",
          details=["The derivative index comes first: `covariant_derivative(T(a, b), c)` is ∇_c T_ab, a head ∇T with the slots "
                   "(c, a, b), the symmetries and identities of T shifted by one, and for the curvature the second Bianchi "
                   "identity. Repeated derivatives give ∇∇T (outermost index first); they do not commute, and `tensor_reduce` "
                   "relates the orders through the commutator.",
                   "The metric and the delta are covariantly constant; scalar coefficients are treated as constants."],
          setup=SETUP,
          examples={"Basic examples": ["covariant_derivative(T(a, b), -c)",
                                       "Rm = riemann_tensor(L, 'Rm')\nric = lambda i, j, k: Rm(k, i, -k, j)\n"
                                       "# nabla_c nabla_a R^c_b - nabla_a nabla_c R^c_b is quadratic in the curvature\n"
                                       "tensor_reduce(covariant_derivative(covariant_derivative(ric(c, -b, d), -a), -c)\n"
                                       "              - covariant_derivative(covariant_derivative(ric(c, -b, d), -c), -a))"]},
          related=["riemann_tensor", "tensor_reduce"], guides=G),
    entry("tensor_basis", [("tensor_basis(heads, free=())", "independent contractions of a product of heads modulo the declared identities."),
                           ("tensor_basis([heads1, heads2, ...], free=())", "the same for a sector of several products (weight-graded)."),
                           ("tensor_basis(R, weight=w)", "scalars of weight w in the curvature R and its covariant derivatives (R = 2, ∇ = 1).")],
          module="wolfsymb.tensor",
          details=["Every slot is contracted except the `free` indices. The canonical monomials are enumerated by orderly "
                   "generation: each step contracts (or assigns a free index to) the first open slot of a canonical partial "
                   "monomial, with open slots treated as interchangeable, so each class is produced once without listing "
                   "all (2n − 1)!! pairings.",
                   "The sector is closed under the identities and reduced as in `tensor_reduce`; the basis is the set of "
                   "monomials without a pivot (the smallest in canonical order are kept).",
                   "Reproduced (PLAN-V4 F1, F1b): 3, 8, 26 Riemann scalars of degree 2, 3, 4 in generic dimension, 6 and 13 "
                   "in four dimensions; 17 scalars of weight 6 with derivatives (15 in four dimensions, 16 in five). The "
                   "algebraic counts agree with the numeric rank of all contractions on random curvature tensors."],
          setup=SETUP,
          examples={"Basic examples": ["Rm = riemann_tensor(L, 'Rm')\n[len(tensor_basis([Rm] * k)) for k in (2, 3)]",
                                       "tensor_basis(Rm, weight=4)"],
                    "Scope": ["# four dimensions: two cubic scalars are dependent\nL4 = index_space('L4', dim=4)\n"
                              "len(tensor_basis([riemann_tensor(L4)] * 3))",
                              "# tensors with free indices\nlen(tensor_basis([Rm, Rm], free=(-a, -b)))"]},
          algorithms="- Counts: S. A. Fulling, R. C. King, B. G. Wybourne and C. J. Cummins, *Normal forms for tensor polynomials: "
                     "I. The Riemann tensor*, Class. Quantum Grav. 9 (1992) 1151–1197. Sectors and certificates: PLAN-V4 §3.12.",
          related=["tensor_reduce", "riemann_tensor"], guides=G),
    entry("levi_civita", [("levi_civita(space, signature)", "the Levi-Civita tensor of a space with an integer dimension and a metric.")],
          module="wolfsymb.tensor",
          details=["Totally antisymmetric in its n slots. A product of two is replaced by the generalised Kronecker delta: "
                   "ε^{a1…an} ε_{b1…bn} = signature · δ^{a1…an}_{b1…bn}, with the metric for pairs of equal variance.",
                   "`signature` (+1 Euclidean, −1 Lorentzian: the sign of the metric determinant) is a convention and must be "
                   "given; without it `ConventionRequiredError` is raised.",
                   "Antisymmetrisation over n + 1 indices (Schouten identities) is applied by `tensor_reduce`."],
          setup=SETUP,
          examples={"Basic examples": ["L3 = index_space('L3', dim=3)\np, q, r, s = L3.indices('p q r s')\neps = levi_civita(L3, signature=1)\n"
                                       "canonicalize_indices(eps(p, q, r) * eps(-p, -q, -s))",
                                       "M = index_space('M', dim=4)\ni, j, k, l = M.indices('i j k l')\nem = levi_civita(M, signature=-1)\n"
                                       "canonicalize_indices(em(i, j, k, l) * em(-i, -j, -k, -l))"],
                    "Possible issues": ["# raises ConventionRequiredError\nlevi_civita(index_space('L3', dim=3))"]},
          related=["index_space", "tensor_reduce"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'index_space': 'L := indexSpace("L", 3)\nindices(L, a, b)\ng := metricTensor(L)\ncanonicalize(g(a, b) g(-b, -a))',
    'tensor_head': 'L := indexSpace("L", 3)\nindices(L, a, b)\nT := tensorHead("T", {L, L}, symmetric(2))\ncanonicalize(T(a, b) - T(b, a))',
    'symmetric': 'L := indexSpace("L", 3)\nindices(L, a, b)\nS := tensorHead("S", {L, L}, symmetric(2))\ncanonicalize(S(a, b) - S(b, a))',
    'antisymmetric': 'L := indexSpace("L", 3)\nindices(L, a, b)\nA := tensorHead("A", {L, L}, antisymmetric(2))\nS := tensorHead("S", {L, L}, symmetric(2))\ncanonicalize(A(a, b) S(-a, -b))',
    'canonicalize_indices': 'L := indexSpace("L", 4)\nindices(L, a, b, c, d)\nR := tensorHead("R", {L, L, L, L}, riemannSymmetry())\ncanonicalize(R(a, b, c, d) + R(b, a, c, d))\ncanonicalize(R(a, b, c, d) R(-c, -d, -a, -b))',
    'riemann_symmetry': 'L := indexSpace("L", 4)\nindices(L, a, b, c, d)\nR := tensorHead("R", {L, L, L, L}, riemannSymmetry())\ncanonicalize(R(a, b, c, d) - R(c, d, a, b))',
    'levi_civita': 'L := indexSpace("L", 3)\nindices(L, a, b, c, d)\neps := leviCivita(L, 1)\ncanonicalize(eps(a, b, c) eps(-a, -b, -d))',
    'tensor_reduce': 'L := indexSpace("L", 4)\nindices(L, a, b, c, d)\nR := tensorHead("R", {L, L, L, L}, riemannSymmetry())\ntensorReduce(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c))',
    'tensor_basis': 'L := indexSpace("L", 4)\nR := riemannTensor(L)\ntensorBasis({R, R})',
    'riemann_tensor': 'L := indexSpace("L", 4)\nindices(L, a, b, c, d)\nR := riemannTensor(L)\ntensorReduce(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c))',
    'covariant_derivative': 'L := indexSpace("L", 3)\nindices(L, a, b, c)\nT := tensorHead("T", {L, L}, symmetric(2))\nnabla(T(a, b), -c)\ncovariantDerivative(T(a, b), -c)',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'antisymmetric': ['antisymmetric(3, slots=(0, 1))'],
    'symmetric': ['symmetric(3, slots=(1, 2))'],
    'index_space': ["index_space('M', dim=4, metric='h')", "index_space('Flat', metric=None)"],
    'levi_civita': ["L3 = index_space('L3', dim=3)\nlevi_civita(L3, signature=1, name='eps')"],
    'riemann_tensor': ["riemann_tensor(index_space('N', dim=4), name='Riem')"],
    'tensor_basis': ["L4 = index_space('L4', dim=4)\nR4 = riemann_tensor(L4)\n(len(tensor_basis([R4] * 3, dimension_identities=True)), len(tensor_basis([R4] * 3, dimension_identities=False)))"],
    'tensor_components': ["L = index_space('L', dim=3)\nV = tensor_head('V', [L])\na = L.indices('a')\ntensor_components(V(a) * V(-a), {'V': [1, 2, 3]}, 3, metric=[[1, 0, 0], [0, 1, 0], [0, 0, 1]])"],
    'tensor_head': ["L = index_space('L', dim=4)\nRiem = tensor_head('Riem', [L] * 4, symmetry=riemann_symmetry(), identities=[cyclic_identity()])\nRiem"],
    'tensor_reduce': ['tensor_reduce(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c), certify=True)', 'tensor_reduce(R(a, b, c, d) * R(-a, -b, -c, -d), dimension_identities=False)'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])


DETAILS = {
    "symmetric": ["Slots are zero-based positions among the n slots of a tensor head; the generators (transpositions "
                  "of neighbouring slots) are passed as the `symmetry` of `tensor_head`.",
                  "`canonicalize_indices` then sorts the symmetric slots."],
    "antisymmetric": ["Slots are zero-based positions among the n slots; each transposition of two of them changes "
                      "the sign, so a term with two equal or contracted symmetric indices in those slots is zero.",
                      "Pass the result as the `symmetry` of `tensor_head`."],
}
for _e in ENTRIES:
    if _e.name in DETAILS and not _e.details:
        _e.details = DETAILS[_e.name]

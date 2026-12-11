"""Indexed tensors: index spaces, tensor heads with slot symmetries, contractions and
canonical forms (PLAN-V4 §3.3 level L1, ``canonicalize_indices``).

>>> L = index_space("L", dim=4)
>>> a, b, c, d = L.indices("a b c d")
>>> R = tensor_head("R", [L] * 4, riemann_symmetry())
>>> canonicalize_indices(R(a, b, c, d) + R(b, a, c, d))
0

A term is a scalar coefficient times a product of tensor factors whose slots carry indices;
an index label that occurs twice in a term (once up, once down) is a dummy, every other one is
free. Sums must agree in their free indices (a zero keeps its free-index signature: typed zero).

``canonicalize_indices`` brings every term to its canonical representative under
- the declared mono-term slot symmetries of each head (permutations with signs),
- permutations of factors with the same head (tensors commute),
- renaming of dummies (and raising/lowering a dummy pair when its space has a metric),
contracts metrics and Kronecker deltas, collects equal terms and drops terms that equal their
own negative. The search is a branch and bound for the lexicographically least form: dummies
are named in order of first appearance, so a prefix of the key depends only on the factors
placed so far, and ties are kept until they separate. Two least forms of opposite sign prove
the term zero. The search runs in C++ (cpp/tensor/canon.cpp).

``tensor_reduce`` (level L2) closes the monomials under identity instances — declared head
identities, the second Bianchi identity and commutators of covariant derivatives
(``riemann_tensor``, ``covariant_derivative``), antisymmetrisation over n + 1 indices in integer
dimension n — and reduces in echelon form; ``certify=True`` returns the instances as a certificate
checked by ``check_certificate``. ``tensor_basis`` enumerates all contractions of a product (or a
weight-graded set of products) and returns the independent ones.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import permutations

from . import _core
from ._core import Expr
from .api import _as_expr, expand, number, together
from .errors import ConventionRequiredError, UnsupportedDomainError

__all__ = ["IndexSpace", "Index", "TensorHead", "TensorExpr", "index_space", "tensor_head", "symmetric",
           "antisymmetric", "riemann_symmetry", "cyclic_identity", "canonicalize_indices", "tensor_reduce",
           "tensor_components", "riemann_tensor", "covariant_derivative", "tensor_basis", "check_certificate",
           "levi_civita", "tensor_witness", "tensor_equal"]


# ---------------------------------------------------------------- spaces and indices

class IndexSpace:
    """An index space with a dimension (integer or symbol) and, optionally, a symmetric metric
    used to raise and lower indices (``metric=None`` for none). A subspace (``L.subspace``) shares
    the metric and delta of its parent; its indices fill slots of the parent and contract with the
    parent's indices, and sibling subspaces are disjoint."""

    def __init__(self, name: str, dim=None, metric: str | None = "g", parent=None):
        self.name = name
        self.dim = _as_expr(dim) if dim is not None else None
        self.parent = parent
        self.curvature = None
        self.epsilon = None
        if parent is not None:
            self.metric, self.delta = parent.metric, parent.delta
            return
        self.metric = TensorHead(metric, [self, self], symmetric(2), role="metric") if metric else None
        self.delta = TensorHead(f"delta{name}", [self, self], role="delta")

    def subspace(self, name: str, dim=None) -> "IndexSpace":
        """A subspace with its own dimension (PLAN-V4 §3.4): its indices may fill slots of this space
        and contract with its indices; the delta between disjoint subspaces is zero."""
        return IndexSpace(name, dim, parent=self)

    def indices(self, names: str):
        out = [Index(n, self) for n in names.replace(",", " ").split()]
        return out[0] if len(out) == 1 else out

    def __repr__(self):
        return f"IndexSpace({self.name!r}, dim={self.dim})"


class Index:
    """An index label of a space; ``-a`` is the lowered index."""

    __slots__ = ("name", "space", "up")

    def __init__(self, name: str, space: IndexSpace, up: bool = True):
        self.name, self.space, self.up = name, space, up

    def __neg__(self):
        return Index(self.name, self.space, not self.up)

    def __pos__(self):
        return self

    def __eq__(self, other):
        return isinstance(other, Index) and (self.name, self.space, self.up) == (other.name, other.space, other.up)

    def __hash__(self):
        return hash((self.name, id(self.space), self.up))

    def __repr__(self):
        return self.name if self.up else f"-{self.name}"


def index_space(name: str, dim=None, metric: str | None = "g") -> IndexSpace:
    return IndexSpace(name, dim, metric)


def _within(sub: IndexSpace, space: IndexSpace) -> bool:
    while sub is not None:
        if sub is space:
            return True
        sub = sub.parent
    return False


def _related(s1: IndexSpace, s2: IndexSpace) -> bool:
    return _within(s1, s2) or _within(s2, s1)


# ---------------------------------------------------------------- symmetries

def _closure(n, gens):
    """All (permutation, sign) generated by gens (new slot i takes old slot perm[i])."""
    ident = (tuple(range(n)), 1)
    seen = {ident[0]: 1}
    todo = [ident]
    out = [ident]
    while todo:
        p, s = todo.pop()
        for q, t in gens:
            r = tuple(p[q[i]] for i in range(n))
            sign = s * t
            if r in seen:
                if seen[r] != sign:
                    seen[r] = 0  # the head vanishes identically
                continue
            seen[r] = sign
            out.append((r, sign))
            todo.append((r, sign))
    return [(p, seen[p]) for p, _ in out]


def symmetric(n: int, slots=None):
    """Generators of total symmetry in the given slots (all n by default)."""
    slots = list(range(n)) if slots is None else list(slots)
    gens = []
    for i in range(len(slots) - 1):
        p = list(range(n))
        p[slots[i]], p[slots[i + 1]] = p[slots[i + 1]], p[slots[i]]
        gens.append((tuple(p), 1))
    return ("generators", n, gens)


def antisymmetric(n: int, slots=None):
    """Generators of total antisymmetry in the given slots (all n by default)."""
    _, _, gens = symmetric(n, slots)
    return ("generators", n, [(p, -1) for p, _ in gens])


def riemann_symmetry():
    """R_abcd = -R_bacd = -R_abdc = R_cdab (mono-term symmetries of the Riemann tensor)."""
    return ("generators", 4, [((1, 0, 2, 3), -1), ((0, 1, 3, 2), -1), ((2, 3, 0, 1), 1)])


# ---------------------------------------------------------------- heads and expressions

class TensorHead:
    """A tensor with slots in index spaces and a mono-term symmetry (from ``symmetric``,
    ``antisymmetric``, ``riemann_symmetry`` or ("generators", n, [(perm, sign), ...]))."""

    def __init__(self, name: str, slots, symmetry=None, role: str = "tensor", identities=()):
        self.name = name
        self.slots = list(slots)
        # Linear multi-term identities: each a list of (coefficient, permutation) meaning
        # sum_j c_j T(idx[perm_j[0]], ...) = 0 (applied by tensor_reduce, not by canonicalize_indices).
        self.identities = [list(i) for i in identities]
        n = len(self.slots)
        gens = []
        if symmetry is not None:
            kind, m, gens = symmetry
            if m != n:
                raise UnsupportedDomainError(f"tensor_head: symmetry for {m} slots, head has {n}")
        self.group = _closure(n, gens)
        self.gid = _core.tensor_group([(list(p), s) for p, s in self.group])
        self.role = role
        for p, _ in self.group:
            if any(self.slots[p[i]] is not self.slots[i] for i in range(n)):
                raise UnsupportedDomainError("tensor_head: a symmetry exchanges slots of different spaces")

    def __call__(self, *idx) -> "TensorExpr":
        if len(idx) != len(self.slots):
            raise UnsupportedDomainError(f"{self.name} takes {len(self.slots)} indices")
        for i, s in zip(idx, self.slots):
            if not isinstance(i, Index) or not _within(i.space, s):
                raise UnsupportedDomainError(f"{self.name}: index {i!r} is not in space {s.name}")
        return TensorExpr._make([(number(1), ((self, tuple(idx)),))])

    def __repr__(self):
        return f"TensorHead({self.name!r}, {[s.name for s in self.slots]})"


def _free_and_check(factors):
    """Free indices (sorted) of a product; checks that a label occurs at most twice, once up and
    once down, in one space."""
    seen = {}
    for _, idx in factors:
        for i in idx:
            seen.setdefault(i.name, []).append(i)
    free = []
    for name, occ in seen.items():
        if len(occ) > 2:
            raise UnsupportedDomainError(f"index {name} occurs more than twice")
        if len(occ) == 2:
            if not _related(occ[0].space, occ[1].space) or occ[0].up == occ[1].up:
                raise UnsupportedDomainError(f"index {name}: a contraction needs one upper and one lower index")
        else:
            free.append(occ[0])
    return tuple(sorted(free, key=lambda i: (i.name, i.up)))


class TensorExpr:
    """A sum of terms coefficient * product of factors, all with the same free indices."""

    __slots__ = ("terms", "free")

    @classmethod
    def _make(cls, terms, free=None):
        self = cls()
        self.terms = list(terms)
        if free is None:
            free = _free_and_check(self.terms[0][1]) if self.terms else ()
        for c, fs in self.terms:
            if _free_and_check(fs) != free:
                raise UnsupportedDomainError("tensor sum: terms with different free indices")
        self.free = free
        return self

    def _coerce(self, other):
        if isinstance(other, TensorExpr):
            return other
        e = _as_expr(other)
        if e == 0:
            return TensorExpr._make([], self.free)
        if self.free:
            raise UnsupportedDomainError("cannot add a scalar to a tensor with free indices")
        return TensorExpr._make([(e, ())], ())

    def __add__(self, other):
        other = self._coerce(other)
        if self.free != other.free:
            raise UnsupportedDomainError(f"tensor sum: free indices {self.free} and {other.free}")
        return TensorExpr._make(self.terms + other.terms, self.free)

    __radd__ = __add__

    def __neg__(self):
        return TensorExpr._make([(-c, fs) for c, fs in self.terms], self.free)

    def __sub__(self, other):
        return self + (-self._coerce(other))

    def __rsub__(self, other):
        return self._coerce(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, TensorExpr):
            terms = [(c1 * c2, f1 + f2) for c1, f1 in self.terms for c2, f2 in other.terms]
            free = _free_and_check(self.terms[0][1] + other.terms[0][1]) if self.terms and other.terms else ()
            return TensorExpr._make(terms, free)
        e = _as_expr(other)
        return TensorExpr._make([(c * e, fs) for c, fs in self.terms], self.free)

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self * (number(1) / _as_expr(other))

    def __eq__(self, other):
        a = canonicalize_indices(self)
        b = canonicalize_indices(self._coerce(other))
        return a.free == b.free and a._key() == b._key()

    def __hash__(self):
        return hash(canonicalize_indices(self)._key())

    def _key(self):
        return tuple((str(c), _term_key(fs)) for c, fs in self.terms)

    def is_zero(self) -> bool:
        return not canonicalize_indices(self).terms

    def __repr__(self):
        if not self.terms:
            return "0"
        parts = []
        for c, fs in self.terms:
            body = " * ".join(f"{h.name}({', '.join(map(repr, idx))})" for h, idx in fs)
            if not fs:
                parts.append(f"({c})")
            elif c == 1:
                parts.append(body)
            elif c == -1:
                parts.append(f"-{body}")
            else:
                parts.append(f"({c}) * {body}")
        return " + ".join(parts).replace("+ -", "- ")


def _term_key(fs):
    return tuple((h.name, tuple((i.name, i.up) for i in idx)) for h, idx in fs)


def tensor_head(name: str, slots, symmetry=None, identities=()) -> TensorHead:
    """A tensor head: slots in index spaces, a mono-term ``symmetry`` and linear multi-term
    ``identities`` (lists of (coefficient, permutation); see ``cyclic_identity``)."""
    return TensorHead(name, slots, symmetry, identities=identities)


def cyclic_identity():
    """The first Bianchi identity R_abcd + R_acdb + R_adbc = 0, for tensor_head(..., identities=[...])."""
    return [(1, (0, 1, 2, 3)), (1, (0, 2, 3, 1)), (1, (0, 3, 1, 2))]


# ---------------------------------------------------------------- metric and delta contraction

def _contract_metrics(c, fs):
    """Contracts metrics and deltas with the other factors (raising, lowering, renaming) and
    takes their traces; returns (coefficient, factors)."""
    fs = list(fs)
    for h, (i, j) in ((h, idx) for h, idx in fs if h.role in ("metric", "delta")):
        if not _related(i.space, j.space):
            return number(0), tuple(fs)  # disjoint subspaces
    changed = True
    while changed:
        changed = False
        for k, (h, idx) in enumerate(fs):
            if h.role not in ("metric", "delta"):
                continue
            i, j = idx
            if i.name == j.name:  # trace: g^a_a or delta^a_a
                if h.role == "metric" and i.up == j.up:
                    continue
                dim = i.space.dim
                if dim is None:
                    raise UnsupportedDomainError(f"trace of {h.name}: the dimension of {h.slots[0].name} is not set")
                c = c * dim
                del fs[k]
                changed = True
                break
            # A dummy shared with another factor: replace it there by the other index.
            for keep, gone in ((i, j), (j, i)):
                for m, (h2, idx2) in enumerate(fs):
                    if m == k:
                        continue
                    pos = [p for p, x in enumerate(idx2) if x.name == gone.name]
                    if not pos:
                        continue
                    p = pos[0]
                    x = idx2[p]
                    if h.role == "delta" and x.up == gone.up:
                        continue  # delta^a_b contracts an upper a with lower b only
                    if h.role == "metric" and x.up == gone.up:
                        continue
                    if not _within(keep.space, h2.slots[p]):
                        continue  # a parent index cannot fill a subspace slot: the delta projects
                    new = Index(keep.name, keep.space, keep.up)
                    idx2 = idx2[:p] + (new,) + idx2[p + 1:]
                    fs[m] = (h2, idx2)
                    del fs[k]
                    changed = True
                    break
                if changed:
                    break
            if changed:
                break
    return c, tuple(fs)


# ---------------------------------------------------------------- canonical form

def _encode(fs, anonymous=None):
    """The integer form of a monomial for the C++ search: head ranks, group ids, label ids per
    slot, variances, space ranks, label name ranks and metric flags (plus the label names)."""
    heads = {n: r for r, n in enumerate(sorted({h.name for h, _ in fs}))}
    spaces = {n: r for r, n in enumerate(sorted({i.space.name for _, idx in fs for i in idx}))}
    ids, names, label, up, space, flip = {}, [], [], [], [], []
    for _, idx in fs:
        row = []
        for i in idx:
            key = object() if i.name == anonymous else i.name
            if key not in ids:
                ids[key] = len(names)
                names.append(i.name)
                flip.append(i.space.metric is not None)
            row.append(ids[key])
        label.append(row)
        up.append([int(i.up) for i in idx])
        space.append([spaces[i.space.name] for i in idx])
    order = {n: r for r, n in enumerate(sorted(set(names)))}
    return ([heads[h.name] for h, _ in fs], [h.gid for h, _ in fs], label, up, space,
            [order[n] for n in names], flip), names


def _decode(fs, names, label, placed):
    """Canonical factors from the C++ result: dummies become d0, d1, ... (prefixed with more d's
    while a free index has such a name)."""
    counts = {}
    for row in label:
        for x in row:
            counts[x] = counts.get(x, 0) + 1
    free_names = {names[x] for x, c in counts.items() if c == 1}
    prefix = "d"
    while any(n.startswith(prefix) and n[len(prefix):].isdigit() for n in free_names):
        prefix += "d"
    out = []
    for k, perm, slots in placed:
        h, idx = fs[k]
        new = [idx[p] for p in perm]
        out.append((h, tuple(Index(f"{prefix}{v}", x.space, bool(u)) if d else x for x, (d, v, u) in zip(new, slots))))
    return tuple(out)


def _canonical_term(fs, anonymous=None):
    """(sign, canonical factors) or (0, None) when the term vanishes by its symmetries. Indices
    named ``anonymous`` are interchangeable free indices (no zero is inferred from signs)."""
    if not fs:
        return 1, ()
    enc, names = _encode(fs, anonymous)
    sign, placed = _core.tensor_canonical_term(*enc, anonymous is not None)
    if sign == 0:
        return 0, None
    return sign, _decode(fs, names, enc[2], placed)


def _narrow(fs):
    """Both occurrences of a dummy in the smaller of their two spaces (a contraction with a
    subspace index restricts the sum to the subspace)."""
    spaces = {}
    for _, idx in fs:
        for x in idx:
            s = spaces.get(x.name)
            spaces[x.name] = x.space if s is None or _within(x.space, s) else s
    if all(x.space is spaces[x.name] for _, idx in fs for x in idx):
        return fs
    return tuple((h, tuple(x if x.space is spaces[x.name] else Index(x.name, spaces[x.name], x.up) for x in idx))
                 for h, idx in fs)


def _epsilon_products(c, fs):
    """Pairs of Levi-Civita factors replaced by signature * generalised Kronecker delta:
    eps(x1..xn) eps(y1..yn) = s * sum_sigma sgn(sigma) prod_i P(x_i, y_sigma(i)), where P is delta
    for opposite variance and the metric for equal variance. Returns a list of (coefficient, factors)."""
    eps = [k for k, (h, _) in enumerate(fs) if h.role == "epsilon"]
    pair = next(((k1, k2) for n, k1 in enumerate(eps) for k2 in eps[n + 1:] if fs[k1][0] is fs[k2][0]), None)
    if pair is None:
        return [(c, fs)]
    k1, k2 = pair
    h = fs[k1][0]
    xs, ys = fs[k1][1], fs[k2][1]
    rest = tuple(f for k, f in enumerate(fs) if k not in pair)
    space = h.slots[0]
    out = []
    for perm in permutations(range(len(xs))):
        factors = []
        for x, y in zip(xs, (ys[p] for p in perm)):
            if x.up == y.up:
                factors.append((space.metric, (x, y)))
            else:
                factors.append((space.delta, (x, y) if x.up else (y, x)))
        out.extend(_epsilon_products(c * (h.signature * _perm_sign(perm)), rest + tuple(factors)))
    return out


def levi_civita(space: IndexSpace, signature=None, name: str = "eps") -> TensorHead:
    """The Levi-Civita tensor of a space with an integer dimension n and a metric: totally
    antisymmetric in its n slots, with eps^{a1..an} eps_{b1..bn} = signature * delta^{a1..an}_{b1..bn}
    (generalised Kronecker delta). ``signature`` is the sign of the metric determinant, +1
    (Euclidean) or -1 (Lorentzian); it is a convention and must be given (PLAN-V4 §3.6)."""
    if signature not in (1, -1):
        raise ConventionRequiredError("levi_civita: signature=+1 (Euclidean) or -1 (Lorentzian) is required")
    if space.metric is None or space.dim is None or not space.dim.is_number():
        raise UnsupportedDomainError("levi_civita: the space needs a metric and an integer dimension")
    n = int(str(space.dim))
    h = TensorHead(name, [space] * n, antisymmetric(n), role="epsilon")
    h.signature = signature
    space.epsilon = h
    return h


def canonicalize_indices(expr):
    """Canonical form of a tensor expression (see the module docstring)."""
    if not isinstance(expr, TensorExpr):
        return expr
    acc = {}
    order = []
    for c, fs in (t for c0, fs0 in expr.terms for t in _epsilon_products(c0, _narrow(fs0))):
        c, fs = _contract_metrics(c, fs)
        if c == 0:
            continue
        sign, can = _canonical_term(fs)
        if sign == 0:
            continue
        key = _term_key(can)
        if key not in acc:
            acc[key] = [number(0), can]
            order.append(key)
        acc[key][0] = acc[key][0] + sign * c
    terms = []
    for key in sorted(order):
        c = together(expand(acc[key][0]))
        if c != 0:
            terms.append((c, acc[key][1]))
    return TensorExpr._make(terms, expr.free)


# ---------------------------------------------------------------- covariant derivatives

def riemann_tensor(space: IndexSpace, name: str = "R") -> TensorHead:
    """The Riemann tensor of the Levi-Civita connection of ``space``: Riemann slot symmetries, the
    first Bianchi identity, and (through ``covariant_derivative``) the second Bianchi identity and
    the commutators of covariant derivatives, (nabla_a nabla_b - nabla_b nabla_a) w_c = R_abc^d w_d
    (Wald's sign convention)."""
    if space.metric is None:
        raise UnsupportedDomainError("riemann_tensor: the space has no metric")
    h = tensor_head(name, [space] * 4, riemann_symmetry(), identities=[cyclic_identity()])
    space.curvature = h
    return h


def _derivative_head(h: TensorHead, space: IndexSpace) -> TensorHead:
    """The head of nabla_e h(...): slot 0 is the derivative index (outermost first), the slots of
    h follow with its symmetries and identities shifted by one; nabla of the curvature carries the
    second Bianchi identity on its first three slots."""
    cache = h.__dict__.setdefault("derivatives", {})
    if space in cache:
        return cache[space]
    n = len(h.slots)
    shift = lambda p: (0,) + tuple(x + 1 for x in p)
    d = TensorHead("∇" + h.name, [space] + h.slots, ("generators", n + 1, [(shift(p), s) for p, s in h.group]),
                   identities=[[(c, shift(p)) for c, p in ident] for ident in h.identities])
    d.base = getattr(h, "base", h)
    d.order = getattr(h, "order", 0) + 1
    d.dspace = space
    d.parent = h
    if d.order == 1 and getattr(space, "curvature", None) is h:
        rest = tuple(range(3, n + 1))
        d.identities.append([(1, (0, 1, 2) + rest), (1, (1, 2, 0) + rest), (1, (2, 0, 1) + rest)])
    cache[space] = d
    return d


def _leibniz(factors, index):
    """nabla_index of a product: a list of factor tuples (metrics and deltas are covariantly constant)."""
    out = []
    for j, (h, idx) in enumerate(factors):
        if h.role in ("metric", "delta"):
            continue
        out.append(factors[:j] + ((_derivative_head(h, index.space), (index,) + idx),) + factors[j + 1:])
    return out


def covariant_derivative(expr, index: Index):
    """nabla_index expr for the Levi-Civita connection of the index's space (Leibniz rule; the
    metric is covariantly constant; scalar coefficients are constants). The derivative index comes
    first: covariant_derivative(T(a, b), c) is nabla_c T_ab."""
    if not isinstance(expr, TensorExpr):
        raise UnsupportedDomainError("covariant_derivative: a tensor expression is required")
    if index.space.metric is None:
        raise UnsupportedDomainError("covariant_derivative: the space has no metric")
    terms = [(c, f2) for c, fs in expr.terms for f2 in _leibniz(fs, index)]
    free = _free_and_check(expr.terms[0][1] + ((None, (index,)),)) if expr.terms else ()
    return TensorExpr._make(terms, free)


# ---------------------------------------------------------------- identity instances (L2)

def _descriptors(fs, dim_identities):
    """The identity instances applicable to the canonical monomial fs: ("identity", k, j) for the
    j-th declared identity of factor k, ("commutator", k, i) for the commutator of the derivative
    slots i and i + 1 of factor k, and ("dimension", positions) for antisymmetrisation over n + 1
    slots (with coset representatives of the slot antisymmetries) in integer dimension n."""
    from itertools import combinations
    for k, (h, idx) in enumerate(fs):
        for j in range(len(h.identities)):
            yield ("identity", k, j)
        if getattr(h, "order", 0) >= 2 and getattr(h.dspace, "curvature", None) is not None:
            for i in range(h.order - 1):
                yield ("commutator", k, i)
    if not dim_identities:
        return
    occ = {}
    for k, (h, idx) in enumerate(fs):
        for j, x in enumerate(idx):
            occ.setdefault(x.name, []).append((k, j, x))
    spaces = {}
    for name, lst in occ.items():
        sp = lst[0][2].space
        if sp.dim is not None and sp.dim.is_number():
            spaces.setdefault(sp, []).append(name)
    for sp, names in spaces.items():
        n = int(str(sp.dim))
        if len(names) < n + 1:
            continue
        for chosen in combinations(sorted(names), n + 1):
            dummies = all(len(occ[x]) == 2 for x in chosen)
            for up in (True, False):
                if dummies and not up:
                    continue  # relabelling the dummies gives the same relation as the upper slots
                pos = []
                for x in chosen:
                    cands = [(k, j) for k, j, i in occ[x] if i.up == up]
                    if not cands:
                        break
                    pos.append(cands[0])
                if len(pos) == n + 1:
                    yield ("dimension", tuple(pos))


def _antisymmetric_pairs(fs, pos):
    """Disjoint pairs (p, q) of the positions whose slots a slot antisymmetry exchanges."""
    pairs, used = [], set()
    for p in range(len(pos)):
        for q in range(p + 1, len(pos)):
            (k1, j1), (k2, j2) = pos[p], pos[q]
            if k1 != k2 or p in used or q in used:
                continue
            h = fs[k1][0]
            swap = list(range(len(h.slots)))
            swap[j1], swap[j2] = j2, j1
            if (tuple(swap), -1) in h.group:
                pairs.append((p, q))
                used |= {p, q}
    return pairs


def _instance_terms(fs, desc):
    """The terms (coefficient, factors) of the identity instance desc on the monomial fs (sum = 0)."""
    kind = desc[0]
    if kind == "identity":
        _, k, j = desc
        h, idx = fs[k]
        return [(Fraction(c), fs[:k] + ((h, tuple(idx[p] for p in perm)),) + fs[k + 1:]) for c, perm in h.identities[j]]
    if kind == "commutator":
        _, k, i = desc
        h, idx = fs[k]
        R = h.dspace.curvature
        a, b = idx[i], idx[i + 1]
        inner_head = h
        for _ in range(i + 2):
            inner_head = inner_head.parent
        inner = idx[i + 2:]
        rhs = []
        for s, x in enumerate(inner):
            p_inner, p_curv = Index("~p", x.space, x.up), Index("~p", x.space, not x.up)
            moved = (inner_head, inner[:s] + (p_inner,) + inner[s + 1:])
            if not x.up:  # + R_abx^p T_..p..
                rhs.append((Fraction(1), ((R, (a, b, x, p_curv)), moved)))
            else:         # - R_abp^x T^..p..
                rhs.append((Fraction(-1), ((R, (a, b, p_curv, x)), moved)))
        for d in reversed(idx[:i]):
            rhs = [(c, f2) for c, f in rhs for f2 in _leibniz(f, d)]
        swapped = idx[:i] + (b, a) + idx[i + 2:]
        return ([(Fraction(1), fs), (Fraction(-1), fs[:k] + ((h, swapped),) + fs[k + 1:])]
                + [(-c, fs[:k] + f + fs[k + 1:]) for c, f in rhs])
    _, pos = desc
    labels = [fs[k][1][j] for k, j in pos]
    pairs = _antisymmetric_pairs(fs, pos)
    terms = []
    for perm in permutations(range(len(pos))):
        if any(perm[p] > perm[q] for p, q in pairs):
            continue
        new = [list(idx) for _, idx in fs]
        for (k, j), q in zip(pos, perm):
            new[k][j] = labels[q]
        terms.append((Fraction(_perm_sign(perm)), tuple((fs[k][0], tuple(new[k])) for k in range(len(fs)))))
    return terms


def _instance_of(fs, desc):
    """_instance(_instance_terms(fs, desc)), with antisymmetrisations of metric-free monomials
    summed in C++."""
    if desc[0] != "dimension" or any(h.role != "tensor" for h, _ in fs):
        return _instance(_instance_terms(fs, desc))
    pos = desc[1]
    enc, names = _encode(fs)
    rel, cans = {}, {}
    for c, placed in _core.tensor_antisymmetrize(*enc, list(pos), _antisymmetric_pairs(fs, pos)):
        can = _decode(fs, names, enc[2], placed)
        key = _term_key(can)
        v = rel.get(key, 0) + c
        if v:
            rel[key] = Fraction(v)
        else:
            rel.pop(key, None)
        cans[key] = can
    return rel, cans


def _instance(terms):
    """The relation sum c_j term_j = 0 among canonical monomials: ({key: Fraction}, {key: factors})."""
    rel, cans = {}, {}
    for coef, fs in terms:
        if any(h.role != "tensor" for h, _ in fs):
            c, fs = _contract_metrics(number(1), fs)
            if not c.is_number():
                raise UnsupportedDomainError("tensor_reduce: a trace with a symbolic dimension inside an identity")
            coef = coef * Fraction(str(c))
        sign, can = _canonical_term(fs)
        if not sign:
            continue
        key = _term_key(can)
        v = rel.get(key, 0) + sign * coef
        if v:
            rel[key] = v
        else:
            rel.pop(key, None)
        cans[key] = can
    return rel, cans


def _perm_sign(p):
    sign, seen = 1, [False] * len(p)
    for i in range(len(p)):
        if seen[i]:
            continue
        j, length = i, 0
        while not seen[j]:
            seen[j] = True
            j = p[j]
            length += 1
        if length % 2 == 0:
            sign = -sign
    return sign


class _Sector:
    """The closure of a set of canonical monomials under the identity instances, with the reduced
    echelon form of the relations (larger monomials eliminated first). With ``certify`` each pivot
    row records its combination of instances."""

    def __init__(self, seeds, dim_identities, certify=False):
        known, todo = {}, []
        for fs in seeds:
            key = _term_key(fs)
            if key not in known:
                known[key] = fs
                todo.append(fs)
        relations = []
        while todo:
            fs = todo.pop()
            for desc in _descriptors(fs, dim_identities):
                rel, cans = _instance_of(fs, desc)
                if not rel:
                    continue
                relations.append((rel, fs, desc))
                for key, can in cans.items():
                    if key not in known:
                        known[key] = can
                        todo.append(can)
        self.known = known
        self.cols = sorted(known, reverse=True)
        self.index = {k: i for i, k in enumerate(self.cols)}
        self.relations = relations
        pivots = {}
        for r, (rel, _, _) in enumerate(relations):
            row = {self.index[k]: Fraction(v) for k, v in rel.items()}
            combo = {r: Fraction(1)} if certify else {}
            while row:
                lead = min(row)
                if lead in pivots:
                    prow, pcombo = pivots[lead]
                    f = row[lead]
                    _axpy(row, -f, prow)
                    _axpy(combo, -f, pcombo)
                    continue
                inv = 1 / row[lead]
                row = {c: v * inv for c, v in row.items()}
                combo = {c: v * inv for c, v in combo.items()}
                for prow, pcombo in pivots.values():
                    f = prow.get(lead)
                    if f:
                        _axpy(prow, -f, row)
                        _axpy(pcombo, -f, combo)
                pivots[lead] = (row, combo)
                break
        self.pivots = pivots

    def basis(self):
        return [self.known[self.cols[i]] for i in range(len(self.cols)) if i not in self.pivots]

    def reduce(self, terms):
        """Normal form of sum c * monomial (canonical monomials of the sector) and the certificate
        [(coefficient, monomial, descriptor)] with expr - normal form = sum coefficient * instance."""
        coeffs = {}
        for c, fs in terms:
            i = self.index[_term_key(fs)]
            coeffs[i] = coeffs.get(i, number(0)) + c
        cert = {}
        for lead in sorted(self.pivots):
            f = coeffs.pop(lead, None)
            if f is None or f == 0:
                continue
            row, combo = self.pivots[lead]
            for c, v in row.items():
                if c != lead:
                    coeffs[c] = coeffs.get(c, number(0)) - f * _q(v)
            for r, v in combo.items():
                cert[r] = cert.get(r, number(0)) + f * _q(v)
        out = []
        for i in sorted(coeffs):
            c = together(expand(coeffs[i]))
            if c != 0:
                out.append((c, self.known[self.cols[i]]))
        certificate = []
        for r in sorted(cert):
            c = together(expand(cert[r]))
            if c != 0:
                _, fs, desc = self.relations[r]
                certificate.append((c, fs, desc))
        return out, certificate


def _axpy(row, f, other):
    for c, v in other.items():
        nv = row.get(c, 0) + f * v
        if nv:
            row[c] = nv
        else:
            row.pop(c, None)


def _q(v):
    return number(v.numerator) / number(v.denominator)


def tensor_reduce(expr, dimension_identities: bool = True, return_basis: bool = False, certify: bool = False):
    """Normal form modulo the declared multi-term identities (PLAN-V4 level L2).

    The monomials of ``expr`` lie in sectors (heads and free indices); each sector is closed
    under the identities of its heads (``tensor_head(..., identities=...)``, e.g. the cyclic
    identity of the Riemann tensor), under the second Bianchi identity and the commutators of
    covariant derivatives (heads made by ``covariant_derivative`` from ``riemann_tensor``), and,
    when the dimension of a space is an integer n and ``dimension_identities`` is set, under
    antisymmetrisation over n + 1 indices of equal variance (vanishing in dimension n). The
    relations are reduced to echelon form with larger canonical monomials eliminated first; the
    result is the unique normal form in the remaining monomials, so two expressions agree modulo
    the identities exactly when their normal forms do.
    With ``return_basis`` also the list of independent monomials of the closed sector; with
    ``certify`` a dict {"value", "certificate", "trust"} whose certificate (instances with
    coefficients, expr - value = sum c_i instance_i) has been checked by ``check_certificate``.
    """
    expr = canonicalize_indices(expr)
    sector = _Sector([fs for _, fs in expr.terms], dimension_identities, certify)
    terms, certificate = sector.reduce(expr.terms)
    out = TensorExpr._make(terms, expr.free)
    if certify:
        if not check_certificate(expr, out, certificate):
            raise RuntimeError("tensor_reduce: the certificate was rejected")
        out = {"value": out, "certificate": certificate, "trust": "certified"}
    if return_basis:
        return out, [TensorExpr._make([(number(1), fs)], expr.free) for fs in sector.basis()]
    return out


def check_certificate(expr, value, certificate) -> bool:
    """Checks expr - value = sum c * instance over the certificate entries (c, monomial,
    descriptor): every descriptor must be an identity instance applicable to its monomial, and
    the instances are regenerated and summed exactly."""
    total = expr - value
    for c, fs, desc in certificate:
        dim = desc[0] == "dimension"
        if desc not in set(_descriptors(fs, dim)):
            return False
        for coef, f2 in _instance_terms(fs, desc):
            total = total - TensorExpr._make([(c * _q(coef), f2)], total.free)
    return canonicalize_indices(total).terms == []


# ---------------------------------------------------------------- bases

def _contractions(heads, free):
    """The canonical monomials (nonzero) of the product of ``heads`` with the free indices ``free``
    and every other slot contracted: orderly generation, where each step contracts or assigns the
    first open slot of a canonical partial monomial (open slots are interchangeable)."""
    for h in heads:
        for s in h.slots:
            if s.metric is None:
                raise UnsupportedDomainError("tensor_basis: every slot space needs a metric")
    level = {None: tuple((h, tuple(Index("~", s, False) for s in h.slots)) for h in heads)}
    step = 0
    while True:
        nxt = {}
        done = True
        for fs in level.values():
            open_slots = [(k, j) for k, (h, idx) in enumerate(fs) for j, x in enumerate(idx) if x.name == "~"]
            used = {x.name for _, idx in fs for x in idx}
            if not open_slots:
                nxt[_term_key(fs)] = fs
                continue
            done = False
            (k, j), rest = open_slots[0], open_slots[1:]
            space = fs[k][1][j].space
            children = []
            for k2, j2 in rest:
                if fs[k2][1][j2].space is space:
                    new = [list(idx) for _, idx in fs]
                    new[k][j] = Index(f"~{step}", space, True)
                    new[k2][j2] = Index(f"~{step}", space, False)
                    children.append(new)
            for x in free:
                if x.name not in used and x.space is space:
                    new = [list(idx) for _, idx in fs]
                    new[k][j] = x
                    children.append(new)
            for new in children:
                child = tuple((fs[m][0], tuple(new[m])) for m in range(len(fs)))
                _, can = _canonical_term(child, anonymous="~")
                nxt.setdefault(_term_key(can), can)
        level = nxt
        step += 1
        if done:
            break
    out = {}
    for fs in level.values():
        if {x.name for _, idx in fs for x in idx if x.name in {f.name for f in free}} != {f.name for f in free}:
            continue
        sign, can = _canonical_term(fs)
        if sign:
            out.setdefault(_term_key(can), can)
    return [out[k] for k in sorted(out)]


def _weight_products(R, weight):
    """Multisets of covariant derivatives of the curvature R with total weight (R = 2, nabla = 1)."""
    space = R.slots[0]
    heads = [R]
    while len(heads) < weight - 1:
        heads.append(_derivative_head(heads[-1], space))
    out = []

    def rec(remaining, smallest, acc):
        if remaining == 0:
            out.append(list(acc))
            return
        for order in range(smallest, remaining - 1):
            if order + 2 <= remaining:
                rec(remaining - order - 2, order, acc + [heads[order]])
    rec(weight, 0, [])
    return out


def tensor_basis(products, free=(), dimension_identities: bool = True, weight=None):
    """A basis of the span of all contractions modulo the declared identities: ``products`` is a
    list of heads (one product) or a list of such lists (a weight-graded sector); every slot is
    contracted except the ``free`` indices. With ``weight`` and a curvature head from
    ``riemann_tensor``, ``products`` is replaced by all products of covariant derivatives of it of
    that weight (R = 2, each nabla = 1). Returns the independent canonical monomials (the smallest
    in canonical order are kept)."""
    if weight is not None:
        products = _weight_products(products, weight)
    elif products and isinstance(products[0], TensorHead):
        products = [products]
    free = tuple(free)
    seeds = [fs for heads in products for fs in _contractions(list(heads), free)]
    sector = _Sector(seeds, dimension_identities)
    fsig = tuple(sorted(free, key=lambda i: (i.name, i.up)))
    return [TensorExpr._make([(number(1), fs)], fsig) for fs in sector.basis()]


# ---------------------------------------------------------------- components (for checks)

def tensor_components(expr, arrays, dim: int, metric=None):
    """Numeric components of a tensor expression in dimension ``dim``: ``arrays`` maps head
    names to nested lists indexed by slot values 0..dim-1 (with all indices up as declared by
    the slots' variance in the expression: the arrays are the components with the variance
    used); ``metric`` is a dim x dim matrix (with its inverse taken for upper metric indices).
    Returns a dict from free-index values (in the order of ``expr.free``) to numbers."""
    from fractions import Fraction
    from itertools import product

    def comp(h, idx, vals):
        if h.role == "epsilon":
            # eps_{0..n-1} = 1 for an orthonormal metric (|det| = 1); upper slots use the inverse metric
            inv = _inverse(metric)
            total = Fraction(0)
            for low in permutations(range(dim)):
                t = Fraction(_perm_sign(low))
                for x, v, l in zip(idx, vals, low):
                    t *= inv[v][l] if x.up else int(v == l)
                total += t
            return total
        if h.role == "delta":
            return 1 if vals[0] == vals[1] else 0
        if h.role == "metric":
            m = metric if not (idx[0].up and idx[1].up) else _inverse(metric)
            if idx[0].up != idx[1].up:
                return 1 if vals[0] == vals[1] else 0
            return m[vals[0]][vals[1]]
        a = arrays[h.name]
        for v in vals:
            a = a[v]
        return a

    out = {}
    free = list(expr.free)
    for fv in product(range(dim), repeat=len(free)):
        total = Fraction(0)
        for c, fs in expr.terms:
            cc = Fraction(str(c)) if c.is_number() else None
            if cc is None:
                raise UnsupportedDomainError("tensor_components: symbolic coefficient")
            dummies = sorted({i.name for _, idx in fs for i in idx} - {f.name for f in free})
            for dv in product(range(dim), repeat=len(dummies)):
                val = {f.name: v for f, v in zip(free, fv)}
                val.update(zip(dummies, dv))
                term = cc
                for h, idx in fs:
                    term *= comp(h, idx, [val[i.name] for i in idx])
                    if term == 0:
                        break
                total += term
        out[fv] = total
    return out


def _inverse(m):
    from fractions import Fraction
    n = len(m)
    a = [[Fraction(m[i][j]) for j in range(n)] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if a[r][col] != 0)
        a[col], a[piv] = a[piv], a[col]
        inv = 1 / a[col][col]
        a[col] = [x * inv for x in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [x - f * y for x, y in zip(a[r], a[col])]
    return [row[n:] for row in a]


# ---------------------------------------------------------------- sound disequality (PLAN-V4 §3.13)

def _is_riemann_group(h) -> bool:
    if len(h.slots) != 4:
        return False
    return {tuple(p): s for p, s in h.group} == {tuple(p): s for p, s in _closure(4, riemann_symmetry()[2])}


def _random_curvature(n, rng):
    """A random exact algebraic curvature tensor: a sum of Kulkarni-Nomizu products of random symmetric integer
    matrices. It has every Riemann symmetry and satisfies the first Bianchi (cyclic) identity."""
    from fractions import Fraction
    from itertools import product as iproduct

    def sym():
        m = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(n)]
        return [[Fraction(m[i][j] + m[j][i]) for j in range(n)] for i in range(n)]
    out = [[[[Fraction(0)] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for _ in range(3):
        h, k = sym(), sym()
        for i, j, l, m in iproduct(range(n), repeat=4):
            out[i][j][l][m] += h[i][l] * k[j][m] + h[j][m] * k[i][l] - h[i][m] * k[j][l] - h[j][l] * k[i][m]
    return out


def _random_projected(h, n, rng):
    """A random exact array with the head's mono-term symmetries: a random array averaged over the symmetry group."""
    from fractions import Fraction
    from itertools import product as iproduct
    k = len(h.slots)
    raw = {idx: Fraction(rng.randint(-5, 5)) for idx in iproduct(range(n), repeat=k)}
    out = {}
    for idx in raw:
        total = Fraction(0)
        for p, sgn in h.group:
            total += sgn * raw[tuple(idx[p[i]] for i in range(k))]
        out[idx] = total / len(h.group)

    def nest(prefix):
        if len(prefix) == k:
            return out[tuple(prefix)]
        return [nest(prefix + [v]) for v in range(n)]
    return nest([])


def _witness_arrays(expr, n, rng):
    arrays = {}
    for _, fs in expr.terms:
        for h, _ in fs:
            if h.role != "tensor" or h.name in arrays:
                continue
            ids = [sorted(map(tuple, i)) for i in h.identities]
            if _is_riemann_group(h) and all(i == sorted(map(tuple, cyclic_identity())) for i in ids):
                arrays[h.name] = _random_curvature(n, rng)
            elif not h.identities:
                arrays[h.name] = _random_projected(h, n, rng)
            else:
                return None      # no sampler for these multi-term identities: no witness, never a false "False"
    return arrays


def _spaces(expr):
    out = []
    for _, fs in expr.terms:
        for h, idx in fs:
            for s in h.slots:
                root = s
                while getattr(root, "parent", None) is not None:
                    root = root.parent
                if root not in out:
                    out.append(root)
    return out


def _integer_dim(dim):
    """The dimension as a Python int when it is an integer (an int or an exact integer expression), else None."""
    if isinstance(dim, bool):
        return None
    if isinstance(dim, int):
        return dim
    if isinstance(dim, Expr) and dim.is_number():
        v = dim.to_python()
        if getattr(v, "denominator", 1) == 1:
            return int(v)
    return None


def tensor_witness(expr, dims=None, seed: int = 0, tries: int = 3):
    """A witness that ``expr`` is not zero (PLAN-V4 §3.13): random exact component arrays that satisfy every declared
    symmetry and identity of its heads (algebraic curvature tensors for Riemann-type heads, symmetry-projected random
    arrays for heads with mono-term symmetries only), in an integer dimension, and a free-index value where the
    components are nonzero. A nonzero component disproves expr = 0 in that dimension, and so for a symbolic
    dimension. ``dims``: the dimensions to try (the space's own when it is an integer, else 2..7). Returns
    {"dimension", "component", "value", "seed"} or None (no nonzero component found, or no sampler for the heads)."""
    import random
    from . import api
    spaces = _spaces(expr)
    if len(spaces) != 1:
        return None
    space = spaces[0]
    fixed = _integer_dim(space.dim)       # an integer dimension: a witness may only come from that dimension
    if fixed is not None:
        dims = [fixed]
    elif dims is None:
        dims = list(range(2, 8))
    sym = space.dim if isinstance(space.dim, Expr) and fixed is None else None
    for n in dims:
        terms = expr.terms
        if sym is not None and sym.kind == "symbol":
            terms = [(api.substitute(c, {sym: api.number(n)}), fs) for c, fs in terms]
        concrete = TensorExpr._make(terms, expr.free)
        eye = [[int(i == j) for j in range(n)] for i in range(n)]
        for t in range(tries):
            rng = random.Random(seed * 1000 + n * 10 + t)
            arrays = _witness_arrays(concrete, n, rng)
            if arrays is None:
                return None
            comps = tensor_components(concrete, arrays, n, eye)
            for k, v in comps.items():
                if v != 0:
                    return {"dimension": n, "component": k, "value": v, "seed": seed * 1000 + n * 10 + t}
    return None


def tensor_equal(a, b=None, dims=None, seed: int = 0) -> dict:
    """Decides a = b (b = 0 by default) with evidence either way (PLAN-V4 §3.13):
    {"equal": True, "trust": "certified", "certificate": ...} when tensor_reduce proves the difference zero modulo the
    declared identities (the certificate is checked), {"equal": False, "witness": ...} when tensor_witness finds a
    nonzero component, and {"equal": None, "reason": ...} when neither is available."""
    diff = a if b is None else a - b
    r = tensor_reduce(diff, certify=True)
    if not r["value"].terms:
        return {"equal": True, "trust": "certified", "certificate": r["certificate"]}
    w = tensor_witness(diff, dims=dims, seed=seed)
    if w is not None:
        return {"equal": False, "witness": w, "normal_form": r["value"]}
    return {"equal": None, "normal_form": r["value"],
            "reason": "the normal form is not zero, but no witness was found (or no sampler exists for these heads)"}

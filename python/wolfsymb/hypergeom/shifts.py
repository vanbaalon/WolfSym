"""Contiguity operators, reduction of integer parameter shifts to a jet basis, certificates, and stable
numerical propagation of parameter recurrences (HG-05; HGE §5.1-5.4).

Algorithm. For a pFq family F of rank r the functions θ^k F (k < r, θ = z d/dz) are a basis of the
module Q(params)(z)<θ>/(L) (L the annihilator), and θ^r F reduces through L. The elementary contiguity
operators (HGE §5.1)

    (θ_X + a_i) F = a_i F(a + e_i),          (θ_X + b_j - 1) F = (b_j - 1) F(b - e_j)

(θ_X the Euler operator of the argument X; for the regularized family the second has no factor b_j - 1)
give r x r "step matrices" with rows θ^k F(shifted) in the basis θ^l F; the opposite directions are their
inverses, defined off the zero set of the determinant. An integer shift is a path in the lattice of
parameter states; composing the step matrices along it gives the reduction
F(params + shift) = sum_k r_k(z) θ^k F. The path is found by Dijkstra in a box around the target with a
goal: "size" (fewest and simplest steps), "divisors" (no step on a singular divisor at the given
parameter values; bypasses through neighbouring states are allowed) or "conditioning" (the sum of
log10 condition numbers of the step matrices at numerical parameters and z). The singular divisor of a
reduction is the union of the parameter factors of the step denominators and inverse determinants on the
path (``divisor``) and of the final coefficient denominators (``result_divisor``).

Certificates. ``SeriesCertificate`` (declare.py): clearing denominators gives D(z) F' = sum N_k(z) θ^k F;
the coefficient of X^N divided by c_N is a rational function of N that must be identically 0, and the
coefficients below the order bound are compared directly, so the identity is proved for all N (and so as
analytic functions). For products of direct steps the operator identity A(θ) = Q L + sum r_k θ^k is also
checked in the Ore algebra wolfsymb.algebra(["D"], ore={"D": (z, "derivation")}) (independent arithmetic).

Stability (HGE §5.4). ``hyper_shift_recurrence`` gives the three-term recurrence
A(n) y(n+1) + B(n) y(n) + C(n) y(n-1) = 0 of y(n) = F(params + n d); ``analyse_recurrence`` its
Poincaré-Perron characteristic roots t (y(n+1)/y(n) ~ t n^kappa (1 + mu/n)), deciding the dominant and the
minimal solution; ``propagate_recurrence`` runs forward (dominant or neutral solutions, with the working
precision raised by the estimated loss log10 of the transfer-matrix condition number) or, for the minimal
solution, backward: Olver's algorithm (forward elimination, automatic end index from its error estimate)
with Miller's backward recurrence as a cross-check, normalised by one anchor. Undecided cases raise
NoStableRecurrence; one anchor for a non-minimal solution raises InsufficientBoundaryData.
"""

from __future__ import annotations

import heapq
import itertools
import math
from dataclasses import dataclass, field

from .. import api
from ..api import Expr, fraction, number, substitute, together
from ..errors import (InsufficientBoundaryData, NoStableRecurrence, SingularShiftOperator,
                      UnsupportedDomainError)
from .declare import Family, SeriesCertificate, as_family, poch
from .system import (Divisor, ThetaOperator, E, T, depends, factor_list, free, integer_value,
                     is_numeric, is_zero, poly_coeffs, to_mp)

__all__ = ["hyper_shift_reduce", "contiguous_relation", "contiguity_operator", "ShiftReduction",
           "ContiguousRelation", "ShiftStep", "plan_shift_path", "hyper_shift_recurrence",
           "ThreeTermRecurrence", "analyse_recurrence", "propagate_recurrence", "PropagationResult",
           "hyper_shift_evaluate"]


# ---------------------------------------------------------------------------------------------- module


def _theta_x(F: Family) -> ThetaOperator:
    """θ_X (the Euler operator of the argument X) as an operator in z: X/(z X'(z)) θ_z."""
    z, X = F.z, F.argument
    if X == z:
        return ThetaOperator.theta(z)
    return ThetaOperator([0, T(X / (z * api.diff(X, z)))], z)


class _Module:
    """The module Q(params)(z)<θ>/(L): vectors of coefficients of θ^k F, k < r."""

    def __init__(self, F: Family):
        self.F = F
        self.L = F.annihilator()
        self.r = self.L.order
        self.z = F.z
        lc = self.L.leading
        self.red = [T(-c / lc) for c in self.L.coeffs[:-1]]       # θ^r F = sum red[k] θ^k F

    def theta(self, v):
        r, z = self.r, self.z
        out = [T(z * api.diff(c, z)) if not is_numeric(c) or depends(c, z) else number(0) for c in v]
        for k in range(r):
            if v[k] == 0:
                continue
            if k + 1 < r:
                out[k + 1] = out[k + 1] + v[k]
            else:
                for j in range(r):
                    out[j] = out[j] + v[k] * self.red[j]
        return [T(c) for c in out]

    def apply(self, op: ThetaOperator, v=None):
        """op applied to the module element v (default F itself)."""
        if v is None:
            v = [number(1)] + [number(0)] * (self.r - 1)
        out = [number(0)] * self.r
        w = v
        for i, c in enumerate(op.coeffs):
            if i:
                w = self.theta(w)
            if c != 0:
                out = [o + c * x for o, x in zip(out, w)]
        return [T(o) for o in out]

    def matrix_of(self, v):
        """Rows θ^k G (k < r) for G = v (a vector in the basis θ^l F)."""
        rows = [v]
        for _ in range(self.r - 1):
            rows.append(self.theta(rows[-1]))
        return rows


def _matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[T(sum((A[i][k] * B[k][j] for k in range(m) if A[i][k] != 0 and B[k][j] != 0), number(0)))
             for j in range(p)] for i in range(n)]


def _det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return T(M[0][0] * M[1][1] - M[0][1] * M[1][0])
    total = number(0)
    for j in range(n):
        if M[0][j] == 0:
            continue
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        total = total + (-1) ** j * M[0][j] * _det(minor)
    return T(total)


def _inverse(M):
    n = len(M)
    d = _det(M)
    if d == 0:
        raise ZeroDivisionError("singular matrix")
    if n == 1:
        return [[T(1 / d)]]
    adj = [[number(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [row[:j] + row[j + 1:] for k, row in enumerate(M) if k != i]
            adj[j][i] = T((-1) ** (i + j) * _det(minor) / d)
    return adj


def _identity(n):
    return [[number(1) if i == j else number(0) for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------------------------- steps


_KINDS = ("raise_upper", "lower_upper", "lower_lower", "raise_lower")


@dataclass
class ShiftStep:
    """One lattice step: ``kind`` in raise_upper (θ + a_i)/a_i, lower_lower (θ + b_j - 1)/(b_j - 1)
    (direct), lower_upper and raise_lower (inverses of the direct steps, defined off the determinant's
    zero set); ``index`` of the parameter; ``state`` the offsets before the step; ``divisors`` where this
    step is singular."""

    kind: str
    index: int
    state: tuple
    divisors: list = field(default_factory=list)

    @property
    def inverse(self) -> bool:
        return self.kind in ("lower_upper", "raise_lower")

    def __repr__(self):
        return f"ShiftStep({self.kind}[{self.index}] at {self.state})"


def contiguity_operator(F, kind: str, index: int = 0) -> ThetaOperator:
    """The direct contiguity operator of a pFq family: kind "raise_upper": (θ_X + a_i)/a_i with
    (that) F = F(a + e_i); "lower_lower": (θ_X + b_j - 1)/(b_j - 1) (regularized: θ_X + b_j - 1) with
    (that) F = F(b - e_j). The inverse directions are not operators with polynomial coefficients; they are
    obtained modulo the annihilator (hyper_shift_reduce)."""
    F = as_family(F)
    th = _theta_x(F)
    if kind == "raise_upper":
        a = F.upper[index]
        if a == 0:
            _singular(F, kind, index, a)
        if F.gauge is not None:          # Kummer U: steps of U itself (declare.Family.gauge_step)
            c, ratio = F.gauge_step(index)
            return ThetaOperator([ratio], F.z) * (th + (a + c)) * ThetaOperator([T(1 / a)], F.z)
        return (th + a) * ThetaOperator([T(1 / a)], F.z)
    if kind == "lower_lower":
        b = F.lower[index]
        if F.regularized:
            return th + (b - 1)
        if is_zero(b - 1):
            _singular(F, kind, index, b - 1)
        return (th + (b - 1)) * ThetaOperator([T(1 / (b - 1))], F.z)
    raise ValueError("kind must be 'raise_upper' or 'lower_lower' (the inverses come from the module)")


def _singular(F, kind, index, expr):
    raise SingularShiftOperator(f"the contiguity step {kind}[{index}] of {F} is singular: {api.to_text(expr)} = 0",
                                data={"kind": kind, "index": index})


def _state_family(F: Family, state) -> Family:
    return F.shifted(state) if any(state) else F


def _step_matrix(F: Family, state, kind: str, index: int, cache=None):
    """The r x r matrix with rows θ^k G' in the basis θ^l G, G = F(state), G' the family after the step."""
    key = (tuple(state), kind, index)
    if cache is not None and key in cache:
        return cache[key]
    G = _state_family(F, state)
    p = F.p
    if kind in ("raise_upper", "lower_lower"):
        mod = _Module(G)
        op = contiguity_operator(G, kind, index)
        M = mod.matrix_of(mod.apply(op))
    else:
        # inverse of the direct step taken from the neighbouring state
        prev = list(state)
        if kind == "lower_upper":
            prev[index] -= 1
            direct = "raise_upper"
        else:
            prev[p + index] += 1
            direct = "lower_lower"
        D = _step_matrix(F, tuple(prev), direct, index, cache)
        try:
            M = _inverse(D)
        except ZeroDivisionError:
            raise SingularShiftOperator(f"the inverse contiguity step {kind}[{index}] at {G} is singular "
                                        "(zero determinant)", data={"kind": kind, "index": index}) from None
    if cache is not None:
        cache[key] = M
    return M


def _step_target(state, kind, index, p):
    s = list(state)
    if kind == "raise_upper":
        s[index] += 1
    elif kind == "lower_upper":
        s[index] -= 1
    elif kind == "lower_lower":
        s[p + index] -= 1
    else:
        s[p + index] += 1
    return tuple(s)


def _param_factors(expr, F: Family) -> list:
    """The factors of expr free of the variable z (parameter divisors) that are not numbers."""
    out = []
    for base, _ in factor_list(expr):
        if is_numeric(base) or depends(base, F.z):
            continue
        out.append(base)
    return out


# generic step divisors per shape, evaluated at states (fast singularity tests during path search)
_GENERIC: dict = {}


def _generic_divisors(F: Family):
    key = (F.p, F.q, F.regularized, F.gauge)
    if key in _GENERIC:
        return _GENERIC[key]
    A = [api.symbol(f"hgA{i + 1}") for i in range(F.p)]
    B = [api.symbol(f"hgB{j + 1}") for j in range(F.q)]
    z = api.symbol("hgz")
    if F.gauge is not None:
        G = Family.kummer_u(A[0], A[0] - A[1] + 1, z)
    else:
        G = Family.pfq(A, B, z, regularized=F.regularized)
    out = {}
    cache = {}
    zero = tuple([0] * (F.p + F.q))
    for kind in _KINDS:
        n = F.p if kind.endswith("upper") else F.q
        for i in range(n):
            try:
                M = _step_matrix(G, zero, kind, i, cache)
            except SingularShiftOperator:
                out[(kind, i)] = None
                continue
            facs = []
            seen = set()
            for row in M:
                for e in row:
                    for f in _param_factors(fraction(e)[1], G):
                        if str(f) not in seen:
                            seen.add(str(f))
                            facs.append(f)
            out[(kind, i)] = facs
    _GENERIC[key] = (A, B, out)
    return _GENERIC[key]


def _step_divisors(F: Family, state, kind, index) -> list:
    """[Divisor] of this step at the given state (expressions in the family's parameters)."""
    A, B, gen = _generic_divisors(F)
    facs = gen.get((kind, index))
    if facs is None:
        return [Divisor(number(0), "zero", "shift_step", f"{kind}[{index}] is singular for every parameter")]
    cache = _cache_for(F)
    key = ("div", tuple(state), kind, index)
    if key in cache:
        return cache[key]
    p = F.p
    sub = {s: x + k for s, x, k in zip(A, F.upper, state[:p])}
    sub.update({s: x + k for s, x, k in zip(B, F.lower, state[p:])})
    out = []
    for f in facs:
        e = T(substitute(f, sub))
        out.append(Divisor(e, "zero", "shift_step", f"{kind}[{index}] at offset {tuple(state)}"))
    cache[key] = out
    return out


def _step_singular_at(F: Family, state, kind, index, values=None, avoid=()) -> bool:
    for d in _step_divisors(F, state, kind, index):
        h = d.holds(values)
        if h is True:
            return True
        for av in avoid:
            if is_zero(T(d.expr) - T(av)) or is_zero(T(d.expr) + T(av)):
                return True
    return False


# ---------------------------------------------------------------------------------------------- planner


def plan_shift_path(F, shift, goal: str = "size", values=None, z=None, avoid=(), pad: int = 2):
    """The cheapest lattice path (a list of ShiftStep) from F to F(params + shift).

    goal "size": fewest steps, direct steps preferred; "divisors": additionally no step that is singular at
    the parameter values (``values``, or the family's own numerical parameters) or on a divisor listed in
    ``avoid`` (expressions e meaning e = 0); "conditioning": the sum of log10 condition numbers of the
    step matrices at numerical parameters and z = ``z``. Raises SingularShiftOperator when every path in the
    box (``pad`` beyond the target) crosses a singular step."""
    F = as_family(F)
    vec = tuple(_shift_vector(F, shift))
    p, nq = F.p, F.q
    dim = p + nq
    lo = [min(0, s) - pad for s in vec]
    hi = [max(0, s) + pad for s in vec]
    numeric = all(is_numeric(x) for x in F.upper + F.lower) or values is not None
    check = goal in ("divisors", "conditioning") or numeric or bool(avoid)
    zval = None
    if goal == "conditioning":
        if z is None:
            raise ValueError("goal='conditioning' needs a value z=...")
        zval = E(z)
    start = tuple([0] * dim)
    dist = {start: 0.0}
    prev = {}
    hscale = 0.05 if goal == "conditioning" else 1.0

    def h(s):                       # A* heuristic: every step costs at least hscale
        return hscale * sum(abs(x - y) for x, y in zip(s, vec))

    heap = [(h(start), 0, start)]
    counter = itertools.count(1)
    cond_cache = {}
    while heap:
        f_, _, s = heapq.heappop(heap)
        d = f_ - h(s)
        if d > dist.get(s, math.inf) + 1e-9:
            continue
        if s == vec:
            break
        for kind in _KINDS:
            n = p if kind.endswith("upper") else nq
            for i in range(n):
                t = _step_target(s, kind, i, p)
                if any(t[k] < lo[k] or t[k] > hi[k] for k in range(dim)):
                    continue
                if check and _step_singular_at(F, s, kind, i, values, avoid):
                    continue
                w = 1.0 + (0.25 if kind in ("lower_upper", "raise_lower") else 0.0)
                # toward the target: a tiny bias keeps monotone paths first among equal costs
                if goal == "conditioning":
                    w = 0.05 + _step_condition(F, s, kind, i, values, zval, cond_cache)
                nd = d + w
                if nd < dist.get(t, math.inf) - 1e-12:
                    dist[t] = nd
                    prev[t] = (s, kind, i)
                    heapq.heappush(heap, (nd + h(t), next(counter), t))
    if vec not in dist:
        raise SingularShiftOperator(f"every lattice path from {F} to the shift {vec} crosses a singular "
                                    "contiguity step", data={"shift": list(vec)},
                                    hint="use the regularized family, a parameter limit (hyper_parameter_limit) "
                                         "or a larger search box (pad)")
    steps = []
    s = vec
    while s != start:
        ps, kind, i = prev[s]
        steps.append(ShiftStep(kind, i, ps, _step_divisors(F, ps, kind, i)))
        s = ps
    steps.reverse()
    return steps


def _step_condition(F, s, kind, i, values, zval, cache) -> float:
    key = (s, kind, i)
    if key in cache:
        return cache[key]
    import mpmath as mp
    G = F.substitute(values) if values else F
    try:
        M = _step_matrix(G, s, kind, i)
        Mn = mp.matrix([[to_mp(substitute(e, {G.z: zval})) for e in row] for row in M])
        c = float(mp.log10(mp.cond(Mn)))
    except Exception:  # noqa: BLE001
        c = 50.0
    cache[key] = max(c, 0.0)
    return cache[key]


def _shift_vector(F: Family, shift) -> list:
    if not F.is_pfq:
        raise UnsupportedDomainError("parameter shifts need a pFq family (the term ratio splits into linear "
                                     "factors)")
    dim = F.p + F.q
    if isinstance(shift, Family):
        out = []
        for x, y in zip(F.upper + F.lower, shift.upper + shift.lower):
            k = integer_value(T(y - x))
            if k is None:
                raise ValueError(f"{shift} is not an integer shift of {F}")
            out.append(k)
        return out
    if isinstance(shift, dict) and F.gauge is not None and set(map(str, shift)) <= {"a", "b"}:
        sh = {str(k): v for k, v in shift.items()}
        return list(Family.kummer_shift(sh.get("a", 0), sh.get("b", 0)))
    if isinstance(shift, dict):
        out = [0] * dim
        params = list(F.upper) + list(F.lower)
        user = False
        for key, k in shift.items():
            k = int(k)
            if isinstance(key, int):
                out[key] += k
                continue
            if isinstance(key, str):
                if key[0] in "ab" and key[1:].isdigit():
                    idx = int(key[1:]) - 1 + (0 if key[0] == "a" else F.p)
                    out[idx] += k
                    continue
                key = api.symbol(key)
            hit = [j for j, x in enumerate(params) if is_zero(x - key)]
            if hit and F._user is None:
                out[hit[0]] += k
                continue
            # a declared parameter appearing inside the pFq parameters (user families)
            user = True
            for j, x in enumerate(params):
                if depends(x, key):
                    d = integer_value(T(substitute(x, {key: key + k}) - x))
                    if d is None:
                        raise ValueError(f"shifting {key} by {k} is not an integer shift of {api.to_text(x)}")
                    out[j] += d
            if depends(F.argument, key):
                raise ValueError(f"the argument depends on {key}: not a contiguity shift")
        return out
    vec = [int(k) for k in shift]
    if len(vec) != dim:
        raise ValueError(f"a shift of a {F.p}F{F.q} family has {dim} entries (upper then lower parameters)")
    return vec


# ---------------------------------------------------------------------------------------------- reduction


@dataclass
class OperatorCertificate:
    """A(θ) = Q L + R in Q(params)(z)<θ> (left division), R = sum r_k θ^k, and A - Q L - R = 0 rechecked in
    the Ore algebra wolfsymb.algebra(["D"], ore={"D": (z, "derivation")})."""

    A: ThetaOperator
    Q: ThetaOperator
    L: ThetaOperator
    proved: bool
    method: str = "ore_left_division"

    def __bool__(self):
        return self.proved


@dataclass
class ShiftReduction:
    """F(params + shift) = sum_k coefficients[k] * basis[k].

    ``basis`` names the basis functions ("F", "θF", ... for the jet basis, or shifted Families);
    ``path`` the lattice steps; ``divisor`` the parameter loci where a step on the path is singular;
    ``result_divisor`` the parameter factors of the coefficient denominators; ``certificate`` a
    SeriesCertificate of D(z) F' = sum N_k(z) θ^k F (exact, all orders); ``operator_certificate`` an
    OperatorCertificate for paths of direct steps."""

    family: Family
    target: Family
    shift: tuple
    basis: list
    coefficients: list
    path: list
    divisor: list
    result_divisor: list
    certificate: SeriesCertificate | None = None
    operator_certificate: OperatorCertificate | None = None
    goal: str = "size"
    matrix: list | None = None

    def expr(self, theta_f=None):
        """sum coefficients[k] * basis value: with the heads when they exist (θF = z d/dz F), else with
        the symbols F, θF (pass theta_f=[e0, e1, ...] to use your own)."""
        if theta_f is None:
            if self.basis and isinstance(self.basis[0], str):
                h = self.family.head()
                if h is not None:
                    vals = [_theta_head(self.family, k) for k in range(len(self.coefficients))]
                else:
                    vals = [api.symbol("F")] + [api.symbol("theta" * k + "F") for k in range(1, len(self.coefficients))]
            else:
                vals = [b.head() if b.head() is not None else api.symbol(f"G{k}") for k, b in enumerate(self.basis)]
        else:
            vals = theta_f
        return sum((c * v for c, v in zip(self.coefficients, vals)), number(0))

    def evaluate(self, values=None, z=None, dps: int = 30):
        """The target value from the basis values computed by mpmath (non-certified; for checks)."""
        import mpmath as mp
        vals = dict(values or {})
        F = self.family.substitute(vals) if vals else self.family
        zz = E(z) if z is not None else None
        sub = dict(vals)
        if zz is not None:
            sub[self.family.z] = zz
        with mp.workdps(dps + 15):
            bvals = _basis_values(self, F, zz, dps + 15)
            cs = [to_mp(T(substitute(c, sub))) for c in self.coefficients]
            v = mp.fsum(c * b for c, b in zip(cs, bvals))
        return +v

    def check_numeric(self, values=None, z=None, dps: int = 40):
        """|reduction - direct| / |direct| at a point, both by mpmath."""
        import mpmath as mp
        with mp.workdps(dps + 15):
            v = self.evaluate(values, z, dps + 10)
            T_ = self.target.substitute(values) if values else self.target
            d = T_.numeric({self.family.z: E(z)} if z is not None else None, dps=dps + 10)
            return abs(v - d) / max(abs(d), mp.mpf(10) ** (-dps - 10))

    def __repr__(self):
        cs = ", ".join(api.to_text(c) if api.leaf_count(c) < 60 else f"<{api.leaf_count(c)} leaves>"
                       for c in self.coefficients)
        return (f"ShiftReduction({self.target} = [{cs}] . {self.basis}; {len(self.path)} steps, "
                f"divisor {[str(d) for d in self.divisor]})")


def _theta_head(F: Family, k: int):
    """θ^k F with the heads: sum_j S(k, j) X^j D_X^j F, D_X^j pFq = prod (a)_j/prod (b)_j pFq(a + j; b + j)
    (regularized: prod (a)_j pFq~(a + j; b + j)); θ = θ_z = m θ_X for X = kappa z^m (any other argument:
    through diff)."""
    from .system import _stirling2
    from .declare import _monomial
    if k == 0:
        return F.head()
    if F.gauge is not None and F.z not in free(F._uz):
        zs = api.symbol("hgzeta")
        a_, b_ = F.kummer_parameters()
        return T(substitute(_theta_head(Family.kummer_u(a_, b_, zs, const=F._uconst), k), {zs: F._uz}))
    X = F.argument
    mono = _monomial(X, F.z) if F.z in free(X) else (number(1), 1)
    if mono is None:
        g = F.head()
        for _ in range(k):
            g = together(F.z * api.diff(g, F.z))
        return g
    m = mono[1]
    out = number(0)
    for j in range(1, k + 1):
        s = _stirling2(k, j)
        if not s:
            continue
        pre = number(1)
        for a in F.upper:
            pre = pre * poch(a, j)
        if not F.regularized:
            for b in F.lower:
                pre = pre / poch(b, j)
        G = F.with_parameters([a + j for a in F.upper], [b + j for b in F.lower])
        out = out + s * T(pre) * X ** j * G.head()
    return m ** k * out


def _basis_values(red: ShiftReduction, F: Family, zz, dps):
    """mpmath values of the basis functions: θ^k F through derivative series (θF = z F', F' a shifted pFq)."""
    import mpmath as mp
    if red.basis and isinstance(red.basis[0], str):
        z = F.z
        X = F.argument
        if zz is None:
            raise ValueError("give z")
        Xv = to_mp(T(substitute(X, {z: zz})))
        zv = to_mp(zz)
        mono = (X == z)
        if not mono:
            f = lambda t: F.numeric(argument=_mp_to_expr(t), dps=dps)  # noqa: E731
            return [f(Xv)] + [_theta_numeric(F, zv, k, dps) for k in range(1, len(red.coefficients))]
        return [_theta_pfq(F, Xv, k, dps) for k in range(len(red.coefficients))]
    return [b.substitute({}).numeric({F.z: zz}, dps=dps) for b in red.basis]


def _mp_to_expr(v):
    """An exact number for an mpmath value (its decimal string as a rational)."""
    import mpmath as mp
    from fractions import Fraction
    v = mp.mpmathify(v)
    if isinstance(v, mp.mpc):
        return E(Fraction(str(v.real))) + E(Fraction(str(v.imag))) * api.I
    return E(Fraction(str(v)))


def _theta_pfq(F: Family, X, k: int, dps: int):
    """θ^k F at X for a pFq with argument X = z: θ^k = sum_j S(k, j) X^j D^j and D^j pFq = (a)_j/(b)_j
    pFq(a + j; b + j) (regularized: D^j pFq~ = prod (a)_j pFq~(a + j; b + j))."""
    import mpmath as mp
    from .system import _stirling2
    from .declare import _mp_pfq
    a = [to_mp(x) for x in F.upper]
    b = [to_mp(x) for x in F.lower]
    t0 = to_mp(F.t0)
    total = mp.mpf(0)
    for j in range(k + 1):
        s = _stirling2(k, j) if k else (1 if j == 0 else 0)
        if not s:
            continue
        pre = mp.mpf(1)
        for x in a:
            pre *= mp.rf(x, j)
        if not F.regularized:
            for y in b:
                pre /= mp.rf(y, j)
        if pre == 0:
            continue
        total += s * X ** j * pre * _mp_pfq([x + j for x in a], [y + j for y in b], X, F.regularized)
    return t0 * total


def _theta_numeric(F, zv, k, dps):
    import mpmath as mp
    f = lambda t: F.numeric({F.z: _mp_to_expr(t)}, dps=dps)  # noqa: E731
    g = f
    for _ in range(k):
        g = (lambda h: (lambda t: t * mp.diff(h, t)))(g)
    return g(zv)


_STEP_CACHE: dict = {}


def _cache_for(F: Family) -> dict:
    """Step matrices of one family, shared by all reductions of it (bounded)."""
    key = F.key() + (str(F.z),)
    if key not in _STEP_CACHE:
        if len(_STEP_CACHE) > 64:
            _STEP_CACHE.clear()
        _STEP_CACHE[key] = {}
    return _STEP_CACHE[key]


def _compose(F: Family, steps, cache=None, zsub=None):
    r = F.annihilator().order
    M = _identity(r)
    cache = {} if cache is None else cache
    for st in steps:
        S = _step_matrix(F, st.state, st.kind, st.index, cache)
        if zsub:
            try:
                S = [[T(substitute(e, zsub)) for e in row] for row in S]
            except ZeroDivisionError:
                raise SingularShiftOperator(f"a step matrix has a pole at {zsub}") from None
        M = _matmul(S, M)
    return M


def hyper_shift_reduce(F, shift, basis="jet", goal: str = "size", values=None, avoid=(), z=None,
                       certify: bool = True, pad: int = 2) -> ShiftReduction:
    """Reduce F(params + shift) to a basis: the jet basis [F, θF, ...] (θ = z d/dz; default) or a list of
    shift vectors (r shifted functions). ``shift``: a vector (upper then lower parameters), a dict
    {parameter: k} (also declared parameters of a user family) or the target Family.

    Returns a ShiftReduction with rational coefficients, the lattice path, its singular divisor, the
    divisor of the coefficients and an exact SeriesCertificate (``certify=False`` skips it). ``goal``,
    ``values``, ``avoid``, ``z``, ``pad``: see plan_shift_path. Raises SingularShiftOperator when the
    parameters (numerical, or ``values``) lie on a divisor that no path avoids.

        F = hyper_family([a, b], [c], z)
        hyper_shift_reduce(F, (1, 0, 0)).coefficients     # [1, 1/a]: F(a+1) = F + θF/a
    """
    return _shift_reduce(F, shift, basis, goal, values, avoid, z, certify, pad)


def _shift_reduce(F, shift, basis, goal, values, avoid, z, certify, pad, _zsub=None) -> ShiftReduction:
    F = as_family(F)
    if F.gauge is not None and F.z not in free(F.argument):
        # a gauged family (Kummer U) at a numerical argument: reduce in a symbolic variable, then substitute
        zs = api.symbol("hgzeta")
        a_, b_ = F.kummer_parameters()
        red = _shift_reduce(Family.kummer_u(a_, b_, zs, const=F._uconst), shift, basis, goal, values, avoid, None,
                            certify, pad)
        try:
            red.coefficients = [T(substitute(c, {zs: F._uz})) for c in red.coefficients]
        except ZeroDivisionError:
            raise SingularShiftOperator(f"the reduction coefficients have a pole at z = {F._uz}") from None
        red.family, red.target = F, F.shifted(red.shift)
        return red
    if F.z not in free(F.argument):
        # a numerical argument: reduce in a symbolic variable, then substitute
        zs = api.symbol("hgzeta")
        F2 = F.with_parameters()
        F2.z, F2.argument = zs, zs
        if certify:
            red = _shift_reduce(F2, shift, basis, goal, values, avoid, None, certify, pad)
            try:
                red.coefficients = [T(substitute(c, {zs: F.argument})) for c in red.coefficients]
            except ZeroDivisionError:
                raise SingularShiftOperator(f"the reduction coefficients have a pole at z = {F.argument}") from None
        else:      # compose the step matrices at the numerical argument (fast)
            red = _shift_reduce(F2, shift, basis, goal, values, avoid, z, False, pad, _zsub={zs: F.argument})
        red.family, red.target = F, F.shifted(red.shift)
        red.certificate = red.certificate      # proved for the symbolic argument (then specialised)
        return red
    vec = tuple(_shift_vector(F, shift))
    target = F.shifted(vec)
    if isinstance(shift, dict) and F._user is not None:
        # declared parameters: the prefactor t0 follows the substitution
        sub = {}
        for key, k in shift.items():
            if not isinstance(key, (int, str)):
                sub[key] = key + int(k)
        if sub:
            target = target.with_parameters(t0=T(substitute(F.t0, sub)))
    steps = plan_shift_path(F, vec, goal=goal, values=values, z=z, avoid=avoid, pad=pad)
    cache = _cache_for(F)
    try:
        M = _compose(F, steps, cache, _zsub)
    except SingularShiftOperator:
        raise
    except ZeroDivisionError as ex:
        raise SingularShiftOperator(f"a contiguity step divides by zero: {ex}") from None
    if target.t0 != F.t0 and F.gauge is None:        # (gauged steps carry the prefactor themselves)
        ratio = T(target.t0 / F.t0)
        M = [[T(ratio * e) for e in row] for row in M]
    row = M[0]
    r = len(row)
    if basis == "jet" or basis is None:
        bnames = ["F"] + ["θ" * k + "F" for k in range(1, r)]
        coeffs = row
        bdiv = []
    else:
        bvecs = [tuple(_shift_vector(F, s)) for s in basis]
        if len(bvecs) != r:
            raise ValueError(f"a basis of a rank-{r} family has {r} functions")
        rows = []
        for bv in bvecs:
            if not any(bv):
                rows.append([number(1)] + [number(0)] * (r - 1))
                continue
            st = plan_shift_path(F, bv, goal=goal, values=values, z=z, avoid=avoid, pad=pad)
            rows.append(_compose(F, st, cache, _zsub)[0])
        Bdet = _det(rows)
        if Bdet == 0:
            raise SingularShiftOperator("the requested basis functions are linearly dependent")
        Binv = _inverse(rows)
        coeffs = [T(sum((row[k] * Binv[k][j] for k in range(r)), number(0))) for j in range(r)]
        bnames = [F.shifted(bv) for bv in bvecs]
        bdiv = [Divisor(f, "zero", "basis", "the basis functions are dependent here")
                for f in _param_factors(Bdet, F)]
    pdiv, seen = [], set()
    for st in steps:
        for d in st.divisors:
            k = str(T(d.expr))
            if k not in seen and not is_numeric(d.expr):
                seen.add(k)
                pdiv.append(d)
    pdiv += bdiv
    rdiv, seen = [], set()
    for c in coeffs:
        for f in _param_factors(fraction(c)[1], F):
            if str(f) not in seen:
                seen.add(str(f))
                rdiv.append(Divisor(f, "zero", "coefficient_pole", "a reduction coefficient has a pole"))
    red = ShiftReduction(F, target, vec, bnames, coeffs, steps, pdiv, rdiv, goal=goal, matrix=M)
    if certify:
        red.certificate = _certify_reduction(F, red)
        if all(not st.inverse for st in steps) and (basis == "jet" or basis is None) and \
                (target.t0 == F.t0 or F.gauge is not None):
            red.operator_certificate = _operator_certificate(F, steps, coeffs)
    return red


def _certify_reduction(F: Family, red: ShiftReduction):
    """SeriesCertificate of D(z) F' - sum N_k θ^k F = 0 (basis "jet") or D F' - sum N_k G_k = 0."""
    z = F.z
    den = number(1)
    for c in red.coefficients:
        d = fraction(c)[1]
        den = T(den * d / api.gcd_poly(den, d))
    Ns = [T(den * c) for c in red.coefficients]
    try:
        if isinstance(red.basis[0], str):
            op = ThetaOperator(Ns, z)
            parts = [(ThetaOperator([den], z), red.target), (-op, F)]
        else:
            parts = [(ThetaOperator([den], z), red.target)] + [
                (ThetaOperator([-Nk], z), G) for Nk, G in zip(Ns, red.basis)]
        return F.series_certificate(parts, statement=f"{red.target} = sum c_k {red.basis}")
    except UnsupportedDomainError:
        return None


def _operator_certificate(F: Family, steps, coeffs):
    A = ThetaOperator([1], F.z)
    for st in steps:
        G = _state_family(F, st.state)
        A = contiguity_operator(G, st.kind, st.index) * A
    L = F.annihilator()
    Q, R = A.divmod(L)
    ok = (R - ThetaOperator(coeffs, F.z)).is_zero()
    if ok:
        try:
            a_el, Alg = A.to_algebra()
            q_el, _ = Q.to_algebra(Alg)
            l_el, _ = L.to_algebra(Alg)
            r_el, _ = R.to_algebra(Alg)
            ok = (a_el - q_el * l_el - r_el).is_zero()
        except Exception:  # noqa: BLE001
            ok = ok
    return OperatorCertificate(A, Q, L, bool(ok))


# ---------------------------------------------------------------------------------------------- relations


@dataclass
class ContiguousRelation:
    """sum_i coefficients[i] * F(params + shifts[i]) = 0 with polynomial coefficients (no common factor);
    ``certificate`` proves it coefficientwise (SeriesCertificate); ``divisor`` the parameter loci where the
    derivation (a step or an inverse) was singular."""

    family: Family
    shifts: list
    coefficients: list
    certificate: SeriesCertificate | None
    divisor: list

    def expr(self, heads: bool = True):
        """sum c_i F_i with the heads when they exist (else symbols named after the shifts)."""
        out = number(0)
        for c, s in zip(self.coefficients, self.shifts):
            G = self.family.shifted(s)
            h = G.head() if heads else None
            if h is None:
                h = api.symbol("F" + "".join(("p" if k > 0 else "m") + str(abs(k)) if k else "o" for k in s))
            out = out + c * h
        return out

    def check_numeric(self, values, z, dps: int = 40):
        """|sum c_i F_i| / max |c_i F_i| at a point (mpmath)."""
        import mpmath as mp
        with mp.workdps(dps + 10):
            terms = []
            sub = {k: E(v) for k, v in values.items()}
            sub[self.family.z] = E(z)
            F = self.family.substitute(values)
            for c, s in zip(self.coefficients, self.shifts):
                terms.append(to_mp(T(substitute(c, sub))) * F.shifted(s).numeric({F.z: E(z)}, dps=dps + 10))
            return abs(mp.fsum(terms)) / max(abs(t) for t in terms)

    def __repr__(self):
        terms = " + ".join(f"({api.to_text(c)}) F{tuple(s)}" for c, s in zip(self.coefficients, self.shifts))
        return f"ContiguousRelation({terms} = 0)"


def contiguous_relation(F, shifts=None, values=None, certify: bool = True) -> ContiguousRelation:
    """The linear relation with polynomial coefficients among r + 1 contiguous functions
    F(params + s), s in ``shifts`` (default for rank 2: a-1, a, a+1 — DLMF 15.5.11 for 2F1). Computed by
    reducing each to the jet basis and taking the kernel (signed maximal minors)."""
    F = as_family(F)
    r = F.annihilator().order
    if shifts is None:
        dim = F.p + F.q
        shifts = []
        for k in range(-1, r):
            v = [0] * dim
            v[0] = k
            shifts.append(tuple(v))
    vecs = [tuple(_shift_vector(F, s)) for s in shifts]
    if len(vecs) != r + 1:
        raise ValueError(f"a relation of a rank-{r} family has {r + 1} functions")
    rows, div, seen = [], [], set()
    for v in vecs:
        if not any(v):
            rows.append([number(1)] + [number(0)] * (r - 1))
            continue
        red = hyper_shift_reduce(F, v, values=values, certify=False)
        rows.append(red.coefficients)
        for d in red.divisor:
            if str(d) not in seen:
                seen.add(str(d))
                div.append(d)
    lam = []
    for i in range(r + 1):
        minor = [row for k, row in enumerate(rows) if k != i]
        lam.append(T((-1) ** i * _det(minor)))
    # clear denominators, remove the content
    den = number(1)
    for c in lam:
        d = fraction(c)[1]
        den = T(den * d / api.gcd_poly(den, d))
    lam = [T(c * den) for c in lam]
    g = None
    for c in lam:
        if c != 0:
            g = c if g is None else api.gcd_poly(g, c)
    if g is not None and g != 0:
        lam = [T(c / g) for c in lam]
    # normalise the sign: first nonzero coefficient with a positive leading numeric content
    cert = None
    if certify:
        z = F.z
        parts = [(ThetaOperator([c], z), F.shifted(v)) for c, v in zip(lam, vecs) if c != 0]
        try:
            cert = F.series_certificate(parts, statement="contiguous relation")
        except UnsupportedDomainError:
            cert = None
    return ContiguousRelation(F, vecs, lam, cert, div)


# ---------------------------------------------------------------------------------------------- recurrences


@dataclass
class ThreeTermRecurrence:
    """A(n) y(n+1) + B(n) y(n) + C(n) y(n-1) = 0 for y(n) = F(params + n * direction)."""

    A: Expr
    B: Expr
    C: Expr
    n: Expr
    family: Family | None = None
    direction: tuple | None = None

    def substitute(self, values):
        vals = {k: E(v) for k, v in values.items()}
        return ThreeTermRecurrence(T(substitute(self.A, vals)), T(substitute(self.B, vals)),
                                   T(substitute(self.C, vals)), self.n, self.family, self.direction)

    def coefficients_at(self, k: int):
        return tuple(T(substitute(x, {self.n: k})) for x in (self.A, self.B, self.C))

    def __repr__(self):
        return (f"ThreeTermRecurrence(({api.to_text(self.A)}) y(n+1) + ({api.to_text(self.B)}) y(n) + "
                f"({api.to_text(self.C)}) y(n-1) = 0)")


def hyper_shift_recurrence(F, direction, n=None) -> ThreeTermRecurrence:
    """The three-term recurrence of y(n) = F(params + n * direction) (rank-2 families), from the contiguous
    relation among the shifts -direction, 0, +direction at the state params + n * direction."""
    F = as_family(F)
    if F.annihilator().order != 2:
        raise UnsupportedDomainError("three-term recurrences need a rank-2 family")
    d = tuple(_shift_vector(F, direction))
    n = n if n is not None else api.symbol("n" if "n" not in {str(s) for s in F.parameters} else "hgn")
    up = [a + n * k for a, k in zip(F.upper, d[:F.p])]
    lo = [b + n * k for b, k in zip(F.lower, d[F.p:])]
    G = F.with_parameters(up, lo)
    rel = contiguous_relation(G, [tuple(-k for k in d), tuple([0] * len(d)), d], certify=False)
    C, B, A = rel.coefficients
    return ThreeTermRecurrence(A, B, C, n, F, d)


# ---------------------------------------------------------------------------------------------- stability


@dataclass
class RecurrenceAnalysis:
    """Poincaré-Perron data: for each solution class y(n+1)/y(n) ~ t n^kappa (1 + mu/n): ``roots`` as
    (t, kappa, mu); ``minimal`` the index of the minimal (recessive) class in ``roots`` or None when no
    class is decided recessive; ``decided`` False when the classes have the same growth to this order."""

    roots: list
    minimal: int | None
    decided: bool
    note: str = ""


def _leading(poly, n):
    """(degree, [c_d, c_{d-1}, ...]) of a polynomial in n with numerical coefficients (mpmath)."""
    cs = poly_coeffs(poly, n)
    if not cs:
        return -1, []
    d = max(cs)
    return d, [to_mp(cs.get(d - i, number(0))) for i in range(d + 1)]


def analyse_recurrence(rec: ThreeTermRecurrence, values=None) -> RecurrenceAnalysis:
    """Characteristic roots of A y(n+1) + B y(n) + C y(n-1) = 0 as n -> +oo (coefficients polynomial in n
    after clearing denominators; numerical after ``values``)."""
    import mpmath as mp
    r = rec.substitute(values) if values else rec
    n = r.n
    den = number(1)
    for x in (r.A, r.B, r.C):
        dd = fraction(x)[1]
        den = T(den * dd / api.gcd_poly(den, dd))
    A, B, C = (T(x * den) for x in (r.A, r.B, r.C))
    for x in (A, B, C):
        if free(x) - {n}:
            raise ValueError("analyse_recurrence needs numerical coefficients (give values=...)")
    dA, a = _leading(A, n)
    dB, b = _leading(B, n)
    dC, c = _leading(C, n)
    if dA < 0 or dC < 0:
        raise NoStableRecurrence("the recurrence degenerates (A or C vanishes identically)")
    out = []
    if dB < 0 or 2 * dB < dA + dC:
        # |t1| = |t2| at the leading order: t^2 = -c/a n^(dC - dA)
        kappa = mp.mpf(dC - dA) / 2
        t = mp.sqrt(-c[0] / a[0])
        return RecurrenceAnalysis([(t, kappa, None), (-t, kappa, None)], None, False,
                                  "equal growth at leading order (B is subdominant)")
    if 2 * dB > dA + dC:
        k1, t1 = dB - dA, -b[0] / a[0]
        k2, t2 = dC - dB, -c[0] / b[0]
        roots = [(t1, mp.mpf(k1), None), (t2, mp.mpf(k2), None)]
        return RecurrenceAnalysis(roots, 1, True, "distinct growth exponents kappa")
    # dA = dB = dC (after the balance) : alpha t^2 + beta t + gamma = 0
    d = dB
    al, be, ga = a[0], b[0], c[0]
    disc = mp.sqrt(be * be - 4 * al * ga)
    ts = [(-be + disc) / (2 * al), (-be - disc) / (2 * al)]
    a1 = (a[1] / a[0]) if len(a) > 1 else 0
    b1 = (b[1] / b[0]) if len(b) > 1 and b[0] != 0 else 0
    c1 = (c[1] / c[0]) if len(c) > 1 else 0
    kappa = mp.mpf(dC - dA) / 2 if dA != dC else mp.mpf(0)
    roots = []
    for t in ts:
        den_ = al * t - ga / t
        mu = None if den_ == 0 else -(al * t * a1 + be * b1 + ga * c1 / t) / den_
        roots.append((t, kappa, mu))
    m0, m1 = abs(ts[0]), abs(ts[1])
    tol = mp.mpf(10) ** (-mp.mp.dps // 2)
    if abs(m0 - m1) > tol * max(m0, m1, 1):
        return RecurrenceAnalysis(roots, 0 if m0 < m1 else 1, True, "distinct moduli |t|")
    mus = [rr[2] for rr in roots]
    if None not in mus and abs(mp.re(mus[0]) - mp.re(mus[1])) > tol:
        return RecurrenceAnalysis(roots, 0 if mp.re(mus[0]) < mp.re(mus[1]) else 1, True,
                                  "equal moduli; distinct algebraic growth n^mu")
    return RecurrenceAnalysis(roots, None, False, "equal growth to second order")


@dataclass
class PropagationResult:
    """The propagated values y(n) for the requested indices.

    ``method``: "forward", "olver" (backward via Olver's algorithm) or "backward_miller"; ``condition``:
    the estimated amplification of anchor errors by the forward recurrence (transfer-matrix norm times
    |anchors| / |y(target)|); ``digits_lost``: log10 of the amplification of the method actually used;
    ``end_index`` the start of the backward recurrence; ``crosscheck``: relative difference between Olver
    and Miller (backward methods)."""

    value: object
    values: dict
    method: str
    condition: float
    digits_lost: float
    analysis: RecurrenceAnalysis | None
    end_index: int | None = None
    crosscheck: object = None
    warnings: list = field(default_factory=list)

    def explain(self) -> str:
        a = self.analysis
        lines = [f"method: {self.method}", f"forward condition ~ 10^{math.log10(max(self.condition, 1)):.1f}",
                 f"estimated digits lost: {self.digits_lost:.1f}"]
        if a is not None:
            lines.append(f"characteristic roots: {[(complex(t), float(k)) for t, k, _ in a.roots]}; {a.note}")
        if self.end_index is not None:
            lines.append(f"backward recurrence started at n = {self.end_index}")
        return "\n".join(lines)


def _numeric_coeffs(rec, k, cache):
    if k in cache:
        return cache[k]
    v = tuple(to_mp(x) for x in rec.coefficients_at(k))
    cache[k] = v
    return v


def _forward(rec, y0, y1, n0, N, cache, track=False):
    """y(n0), y(n0+1) -> y(n0+2..N); with track, also the transfer-matrix norm."""
    import mpmath as mp
    ys = {n0: y0, n0 + 1: y1}
    P = mp.matrix([[1, 0], [0, 1]])
    for k in range(n0 + 1, N):
        A, B, C = _numeric_coeffs(rec, k, cache)
        if A == 0:
            raise SingularShiftOperator(f"the recurrence is singular at n = {k} (A(n) = 0)", data={"n": k})
        ys[k + 1] = -(B * ys[k] + C * ys[k - 1]) / A
        if track:
            M = mp.matrix([[-B / A, -C / A], [1, 0]])
            P = M * P
    return ys, P


def _olver(rec, y0, n0, N, eps, cache, nmax):
    """The minimal solution with y(n0) = y0 on n0..N: Olver's forward elimination with automatic end."""
    import mpmath as mp
    # c_n p_{n+1} = b_n p_n - a_n p_{n-1} with c = A, b = -B, a = C; e_n = (a_n/c_n) e_{n-1}
    p = {n0: mp.mpf(0), n0 + 1: mp.mpf(1)}
    e = {n0: y0}
    S = None
    k = n0
    small = 0
    while True:
        k += 1
        A, B, C = _numeric_coeffs(rec, k, cache)
        if A == 0:
            raise SingularShiftOperator(f"the recurrence is singular at n = {k} (A(n) = 0)", data={"n": k})
        p[k + 1] = (-B * p[k] - C * p[k - 1]) / A
        e[k] = (C / A) * e[k - 1]
        if k >= N:
            term = e[k] / (p[k] * p[k + 1])
            ref = abs(e[N] / (p[N] * p[N + 1])) if N > n0 else abs(y0)
            if abs(term) <= eps * max(ref, mp.mpf(10) ** (-mp.mp.dps * 3)):
                small += 1
                if small >= 3:
                    break
            else:
                small = 0
        if k - n0 > nmax:
            raise NoStableRecurrence("Olver's algorithm did not reach the requested accuracy",
                                     data={"steps": k - n0})
    end = k
    y = {end + 1: mp.mpf(0)}
    for j in range(end, n0 - 1, -1):
        y[j] = (e[j] + y[j + 1] * p[j]) / p[j + 1] if j > n0 else y0
    return {j: y[j] for j in range(n0, N + 1)}, end


def _miller(rec, y0, n0, N, start, cache):
    import mpmath as mp
    y = {start + 1: mp.mpf(0), start: mp.mpf(10) ** (-10)}
    for k in range(start, n0, -1):
        A, B, C = _numeric_coeffs(rec, k, cache)
        if C == 0:
            raise SingularShiftOperator(f"the backward recurrence is singular at n = {k} (C(n) = 0)")
        y[k - 1] = -(A * y[k + 1] + B * y[k]) / C
    s = y0 / y[n0]
    return {j: y[j] * s for j in range(n0, N + 1)}


def propagate_recurrence(rec: ThreeTermRecurrence, anchors: dict, target: int, values=None, digits: int = 30,
                         solution: str = "auto", max_loss: float | None = None, nmax: int = 100000):
    """y(target) for y(n) solving A y(n+1) + B y(n) + C y(n-1) = 0 from anchor values (a dict
    {n: value}, mpmath numbers or exact numbers) at ``digits`` digits, in a numerically stable way.

    ``solution``: "auto" (decide from the anchors: minimal when their ratio agrees with the minimal
    solution's to the anchors' precision), "minimal" (one anchor suffices), "dominant". Forward recurrence is
    used when its estimated loss stays below ``max_loss`` digits (default digits/2) after the working
    precision is raised by that loss; otherwise the minimal solution is computed backward (Olver, checked
    by Miller). Targets below the anchors use the reflected recurrence. Raises InsufficientBoundaryData,
    NoStableRecurrence or SingularShiftOperator."""
    import mpmath as mp
    rec = rec.substitute(values) if values else rec
    keys = sorted(anchors)
    if not keys:
        raise InsufficientBoundaryData("no anchor value given")
    if target < keys[0]:
        # reflect n -> -n: A(-m) y(-m+1) + ... ; write u(m) = y(-m)
        m = rec.n
        rr = ThreeTermRecurrence(substitute(rec.C, {m: -m}), substitute(rec.B, {m: -m}),
                                 substitute(rec.A, {m: -m}), m, rec.family, rec.direction)
        res = propagate_recurrence(rr, {-k: v for k, v in anchors.items()}, -target, None, digits,
                                   solution, max_loss, nmax)
        res.values = {-k: v for k, v in res.values.items()}
        return res
    max_loss = digits / 2 if max_loss is None else max_loss
    with mp.workdps(digits + 20):
        an = {k: (to_mp(v) if isinstance(v, Expr) else mp.mpmathify(v)) for k, v in anchors.items()}
        n0 = keys[0]
        cache = {}
        try:
            analysis = analyse_recurrence(rec)
        except (ValueError, NoStableRecurrence):
            analysis = None
        if target == n0:
            return PropagationResult(an[n0], {n0: an[n0]}, "anchor", 1.0, 0.0, analysis)
        two = (n0 + 1) in an
        # forward condition estimate ||T|| |anchors| / |y(target)| (T the transfer matrix); the forward
        # value itself is a lower bound for |y(target)| only for dominant solutions, so for a minimal
        # solution the estimate is recomputed with the backward value below
        cond = math.inf
        Pnorm = None
        if two:
            with mp.workdps(30):
                ys, P = _forward(rec, an[n0], an[n0 + 1], n0, target, {}, track=True)
                Pnorm = mp.mnorm(P, 1)
                num = Pnorm * max(abs(an[n0]), abs(an[n0 + 1]))
                cond = float(num / max(abs(ys[target]), mp.mpf(10) ** -300))
        wants_min = solution == "minimal"
        if solution == "auto" and analysis is not None and analysis.decided and two:
            # is the anchor pair the minimal solution? compare with the minimal ratio (Olver from n0)
            try:
                with mp.workdps(digits + 20):
                    ymin, _ = _olver(rec, an[n0], n0, n0 + 1, mp.mpf(10) ** (-digits - 10), cache, nmax)
                rel = abs(ymin[n0 + 1] - an[n0 + 1]) / max(abs(an[n0 + 1]), mp.mpf(10) ** -300)
                wants_min = rel < mp.mpf(10) ** (-digits * 0.8) or (cond > 10 ** max_loss and rel < mp.mpf(10) ** (-digits / 3))
            except NoStableRecurrence:
                wants_min = False
        if not two and not wants_min:
            raise InsufficientBoundaryData(
                "a second-order recurrence needs two anchors (or solution='minimal' with one)",
                data={"anchors": keys}, hint="give y(n0) and y(n0+1), or declare the minimal solution")
        loss = math.log10(max(cond, 1.0)) if cond != math.inf else math.inf
        if not wants_min and loss <= max_loss:
            with mp.workdps(digits + int(loss) + 15):
                ys, _ = _forward(rec, an[n0], an[n0 + 1], n0, target, cache)
            warn = ["W_NEAR_SINGULAR"] if loss > digits / 4 else []
            return PropagationResult(+ys[target], ys, "forward", cond, loss, analysis, warnings=warn)
        if analysis is None or not analysis.decided or analysis.minimal is None:
            raise NoStableRecurrence(
                "forward recurrence would lose about %s digits and no minimal solution is decided" %
                ("all" if loss == math.inf else f"{loss:.0f}"),
                data={"forward_condition": cond}, hint="compute independent anchors near the target, "
                "or evaluate the target directly")
        if not wants_min:
            raise NoStableRecurrence(
                f"the requested solution is dominant but forward recurrence loses about {loss:.0f} digits",
                data={"forward_condition": cond})
        eps = mp.mpf(10) ** (-digits - 5)
        ys, end = _olver(rec, an[n0], n0, target, eps, cache, nmax)
        ym = _miller(rec, an[n0], n0, target, end + 10, cache)
        cross = abs(ym[target] - ys[target]) / max(abs(ys[target]), mp.mpf(10) ** -300)
        if Pnorm is not None:
            cond = float(Pnorm * max(abs(an[n0]), abs(an[n0 + 1])) / max(abs(ys[target]), mp.mpf(10) ** -300))
        return PropagationResult(+ys[target], ys, "olver", cond, 0.0, analysis, end_index=end,
                                 crosscheck=cross)


def hyper_shift_evaluate(F, direction, N: int, values=None, z=None, digits: int = 30, solution="auto"):
    """F(params + N * direction) numerically through the three-term recurrence in that direction,
    with anchors F, F(params + direction) by mpmath (non-certified) and the stable direction chosen by
    propagate_recurrence. Returns a PropagationResult."""
    import mpmath as mp
    F = as_family(F)
    G = F.substitute(values) if values else F
    rec = hyper_shift_recurrence(G, direction)
    zz = E(z) if z is not None else None
    if zz is not None:
        rec = rec.substitute({G.z: zz})
    d = tuple(_shift_vector(G, direction))
    with mp.workdps(digits + 20):
        sub = {G.z: zz} if zz is not None else None
        y0 = G.numeric(sub, dps=digits + 20)
        y1 = G.shifted(d).numeric(sub, dps=digits + 20)
    anchors = {0: y0, 1: y1} if N >= 0 else {0: y0, -1: G.shifted(tuple(-k for k in d)).numeric(sub, dps=digits + 20)}
    return propagate_recurrence(rec, anchors, N, digits=digits, solution=solution)

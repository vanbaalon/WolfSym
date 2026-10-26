"""Multivariate Horn series and their Pfaffian systems (HG5, research release; HGE-1 §9.1, §12.6).

A Horn series is F(z) = c_0 sum_{n >= 0} c_n z^n (multi-indices n in N^d) whose coefficient ratios are rational,

    c_{n + e_i} / c_n = P_i(n) / Q_i(n),     Q_i divisible by (n_i + 1).

This module turns the ratios into the holonomic data used by the certified numerics (multi.py):

- ``annihilators``: the Horn operators L_i = Q_i(theta - e_i) - z_i P_i(theta) (theta_i = z_i d/dz_i; the
  coefficients z_i are on the left, so L_i F = 0 term by term: sum Q_i(n - e_i) c_n z^n = sum P_i(m) c_m z^(m+e_i));
- ``groebner``: a Groebner basis of the left ideal they generate in the rational theta-algebra
  Q(params)(z)<theta_1..theta_d> (graded reverse lexicographic order, Buchberger with Leibniz' rule
  theta^b c = sum_g binom(b, g) theta^g(c) theta^(b-g)); the standard monomials are a basis of the quotient,
  their number is the holonomic rank (F1: 3; F2, F3, F4: 4; Lauricella F_D in d variables: d + 1);
- ``pfaffian``: matrices B_i with theta_i Y = B_i Y for Y = (theta^s F)_s over the standard monomials, and
  A_i = B_i / z_i with d Y / d z_i = A_i Y; ``integrability`` checks d_i A_j - d_j A_i - [A_i, A_j] = 0
  ([A, B] = AB - BA; the convention of HGE-1 §9.1, from d_i d_j Y = d_j d_i Y);
- ``singular_locus``: the irreducible factors of the denominators of the A_i (F1: x, y, x - 1, y - 1, x - y;
  F2: x, y, x + y - 1 (and x - 1, y - 1 for other solutions); F4: x, y, (1 - x - y)^2 - 4 x y);
- ``convergence``: Horn's theorem with the limits Phi_i(mu) = lim P_i(t mu)/Q_i(t mu): |z| is in the domain of
  absolute convergence iff |z_i| < 1/|Phi_i(e_i)| and for every direction mu some |z_i| < 1/|Phi_i(mu)|
  (F1: max(|x|, |y|) < 1, F2: |x| + |y| < 1, F4: sqrt|x| + sqrt|y| < 1);
- ``residues`` / ``local_exponents`` / ``resonant_locus`` / ``rank_at``: the residue matrices of the connection
  along each component (their eigenvalues are the local exponents, constant along a component), the parameter
  conditions where exponents differ by integers (logarithms; non-generic monodromy) and the Groebner rank at a
  specific parameter point (rank jumps are reported, not hidden; HGE-1 §9.3).

Constructors: ``horn_series(indices, variables, coefficient_ratio, base_coefficient=1)`` and the classical
families ``appell_f1``, ``appell_f2``, ``appell_f3``, ``appell_f4``, ``lauricella_fd`` (DLMF 16.13, 16.15).
Values, continuation, monodromy: multi.py (``multi_eval``, ``multi_continue``, ``multi_monodromy``).

Coverage and limits (HGE-1 §16): the generic elimination is a plain Buchberger over Q(params)(z) and is meant
for small systems (two or three variables, rank <= 5); larger Horn systems should be given as explicit
Pfaffian matrices (``PfaffianSystem(...)``), which the numerics accept directly.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from fractions import Fraction
from math import comb

from .. import api
from ..api import Expr, diff, expand, fraction, number, substitute, together
from ..errors import NoCertifiedMethod, ResonanceNeedsLimit, UnsupportedDomainError
from .system import E, T, as_fraction, depends, factor_list, is_zero

__all__ = ["HornSeries", "ThetaOp", "PfaffianSystem", "horn_series", "horn_pfaffian_system", "appell_f1",
           "appell_f2", "appell_f3", "appell_f4", "lauricella_fd", "pochhammer_structure"]


# ============================================================================================== theta-operators


def _grevlex(alpha):
    return (sum(alpha), tuple(-a for a in reversed(alpha)))


def _divides(a, b) -> bool:
    return all(x <= y for x, y in zip(a, b))


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def _lcm(a, b):
    return tuple(max(x, y) for x, y in zip(a, b))


class _ThetaRing:
    """The rational theta-algebra in the variables z (coefficients: rational functions of z and parameters)."""

    def __init__(self, variables):
        self.z = tuple(variables)
        self.d = len(self.z)
        self._cache = {}
        self.divisor = {}   # parameter-only factors of the leading coefficients divided out (generic steps)

    def theta_coeff(self, c: Expr, gamma) -> Expr:
        """theta^gamma (c) as a function (theta_i c = z_i dc/dz_i)."""
        if not any(gamma):
            return c
        key = (c, gamma)
        hit = self._cache.get(key)
        if hit is not None:
            return hit
        i = next(k for k, g in enumerate(gamma) if g)
        prev = self.theta_coeff(c, gamma[:i] + (gamma[i] - 1,) + gamma[i + 1:])
        out = together(self.z[i] * diff(prev, self.z[i]))
        self._cache[key] = out
        return out

    def mul_theta(self, beta, op: dict) -> dict:
        """theta^beta * op (Leibniz)."""
        out: dict = {}
        ranges = [range(b + 1) for b in beta]
        for alpha, c in op.items():
            for gamma in itertools.product(*ranges):
                w = 1
                for b, g in zip(beta, gamma):
                    w *= comb(b, g)
                cg = self.theta_coeff(c, tuple(gamma))
                if cg == 0:
                    continue
                mono = _add(_sub(beta, gamma), alpha)
                out[mono] = out.get(mono, number(0)) + w * cg
        return self.clean(out)

    @staticmethod
    def clean(op: dict) -> dict:
        out = {}
        for k, v in op.items():
            v = together(v)
            if v != 0:
                out[k] = v
        return out

    @staticmethod
    def lead(op: dict):
        return max(op, key=_grevlex)

    def monic(self, op: dict) -> dict:
        lm = self.lead(op)
        lc = op[lm]
        if api.free_symbols(lc):
            zs = set(self.z)
            for part in fraction(lc):
                for base, _ in factor_list(part):
                    fs = api.free_symbols(base)
                    if fs and not (fs & zs):
                        self.divisor[api.to_text(base)] = base
        return self.clean({k: v / lc for k, v in op.items()})

    def combine(self, f: dict, c: Expr, g: dict) -> dict:
        """f - c g."""
        out = dict(f)
        for k, v in g.items():
            out[k] = out.get(k, number(0)) - c * v
        return self.clean(out)

    def reduce(self, op: dict, G: list) -> dict:
        """The full normal form of op modulo the monic basis G."""
        f = dict(op)
        rem = {}
        while f:
            a = self.lead(f)
            c = f[a]
            for g in G:
                lg = self.lead(g)
                if _divides(lg, a):
                    t = self.mul_theta(_sub(a, lg), g)
                    f = self.combine(f, c, t)
                    break
            else:
                rem[a] = c
                del f[a]
        return rem

    def groebner(self, ops: list, max_basis: int = 60) -> list:
        G = [self.monic(o) for o in ops if o]
        pairs = [(i, j) for i in range(len(G)) for j in range(i)]
        while pairs:
            i, j = pairs.pop(0)
            f, g = G[i], G[j]
            a, b = self.lead(f), self.lead(g)
            m = _lcm(a, b)
            s = self.combine(self.mul_theta(_sub(m, a), f), number(1), self.mul_theta(_sub(m, b), g))
            r = self.reduce(s, G)
            if r:
                G.append(self.monic(r))
                if len(G) > max_basis:
                    raise NoCertifiedMethod("horn: the Groebner basis grows beyond the budget (HGE-1 §16: give an "
                                            "explicit Pfaffian system instead)")
                k = len(G) - 1
                pairs.extend((k, q) for q in range(k))
        # minimal and reduced
        lms = [self.lead(g) for g in G]
        keep = []
        for i, g in enumerate(G):
            if any(j != i and _divides(lms[j], lms[i]) and (lms[j] != lms[i] or j < i) for j in range(len(G))):
                continue
            keep.append(g)
        red = []
        for i, g in enumerate(keep):
            others = [h for h in keep if h is not g]
            lg = self.lead(g)
            tail = {k: v for k, v in g.items() if k != lg}
            tail = self.reduce(tail, others) if tail else {}
            tail[lg] = number(1)
            red.append(tail)
        return sorted(red, key=lambda g: _grevlex(self.lead(g)))

    def to_text(self, op: dict) -> str:
        parts = []
        for a in sorted(op, key=_grevlex, reverse=True):
            mono = "*".join(f"theta{i + 1}" + (f"^{e}" if e > 1 else "") for i, e in enumerate(a) if e)
            c = api.to_text(op[a])
            parts.append(f"({c})" + (f"*{mono}" if mono else ""))
        return " + ".join(parts) if parts else "0"


@dataclass
class ThetaOp:
    """An element sum_alpha c_alpha(z) theta^alpha of the rational theta-algebra (coefficients on the left)."""

    terms: dict
    variables: tuple

    def __repr__(self):
        return "ThetaOp(" + _ThetaRing(self.variables).to_text(self.terms) + ")"

    @property
    def leading_monomial(self):
        return _ThetaRing.lead(self.terms)

    def apply(self, f: Expr) -> Expr:
        """The operator applied to an expression in the variables."""
        z = self.variables
        out = number(0)
        for alpha, c in self.terms.items():
            g = E(f)
            for i, e in enumerate(alpha):
                for _ in range(e):
                    g = z[i] * diff(g, z[i])
            out = out + c * g
        return out

    def on_series(self, coeff, n_max: int) -> bool:
        """True when the operator, with its coefficient denominators cleared, kills sum coeff(n) z^n through total
        degree n_max (coeff: multi-index -> Expr). The truncation does not affect those degrees because the cleared
        coefficients are polynomials and theta preserves degrees."""
        z = self.variables
        d = len(z)
        den = number(1)
        for c in self.terms.values():
            q = fraction(c)[1]
            den = together(den * q / api.gcd_poly(den, q)) if hasattr(api, "gcd_poly") else den * q
        cleared = ThetaOp({k: together(v * den) for k, v in self.terms.items()}, z)
        idx = [n for n in itertools.product(range(n_max + 1), repeat=d) if sum(n) <= n_max]
        F = number(0)
        for n in idx:
            mono = number(1)
            for zi, e in zip(z, n):
                mono = mono * zi ** e
            F = F + coeff(n) * mono
        out = expand(together(cleared.apply(F)))
        if out == 0:
            return True
        for key, c in api.coefficients(out, list(z)).items():
            if sum(int(k) for k in key) <= n_max and together(c) != 0:
                return False
        return True


# ============================================================================================== Pfaffian systems


def _mat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[together(sum((A[i][k] * B[k][j] for k in range(m)), number(0))) for j in range(p)] for i in range(n)]


@dataclass
class PfaffianSystem:
    """dY/dz_i = A[i] Y (rank x rank matrices of rational functions of z and the parameters).

    ``basis``: the standard monomials theta^s (Y_s = theta^s F), ``B``: the theta-form matrices
    (theta_i Y = B[i] Y, A[i] = B[i] / z_i), ``variables``, ``parameters`` (symbols left free).
    Built by ``HornSeries.pfaffian()`` or directly from explicit matrices (``from_matrices``).
    """

    A: list
    variables: tuple
    basis: list = field(default_factory=list)
    B: list = field(default_factory=list)
    parameters: tuple = ()
    _locus: list | None = field(default=None, init=False, repr=False)
    _den: Expr | None = field(default=None, init=False, repr=False)

    @classmethod
    def from_matrices(cls, A, variables, basis=None, parameters=()):
        A = [[[together(E(e)) for e in row] for row in M] for M in A]
        z = tuple(variables)
        B = [[[together(z[i] * e) for e in row] for row in A[i]] for i in range(len(z))]
        return cls(A=A, variables=z, basis=list(basis or range(len(A[0]))), B=B, parameters=tuple(parameters))

    @property
    def rank(self) -> int:
        return len(self.A[0])

    @property
    def nvars(self) -> int:
        return len(self.variables)

    def __repr__(self):
        return (f"PfaffianSystem(rank={self.rank}, variables={[api.to_text(v) for v in self.variables]}, "
                f"basis={self.basis})")

    # ---- integrability
    def curvature(self, i: int, j: int, sign: int = -1) -> list:
        """d_i A_j - d_j A_i + sign [A_i, A_j] (sign = -1 is the convention of dY/dz = A Y)."""
        z = self.variables
        Ai, Aj = self.A[i], self.A[j]
        P, Q = _mat_mul(Ai, Aj), _mat_mul(Aj, Ai)
        r = self.rank
        return [[together(diff(Aj[a][b], z[i]) - diff(Ai[a][b], z[j]) + sign * (P[a][b] - Q[a][b]))
                 for b in range(r)] for a in range(r)]

    def integrability(self, sign: int = -1) -> bool:
        """True when d_i A_j - d_j A_i - [A_i, A_j] = 0 identically (exact rational-function arithmetic) for all
        i < j. ``sign=+1`` tests the opposite convention (used by the convention test)."""
        for i in range(self.nvars):
            for j in range(i + 1, self.nvars):
                if any(e != 0 for row in self.curvature(i, j, sign) for e in row):
                    return False
        return True

    # ---- singular locus
    def denominators(self) -> list:
        out = []
        for M in self.A:
            for row in M:
                for e in row:
                    if e != 0:
                        out.append(fraction(e)[1])
        return out

    def singular_locus(self) -> list:
        """The irreducible components (polynomials in z, normalised up to a constant) of the polar locus of the
        A_i, with the parameter-only factors removed (those are reported by ``parameter_divisor``)."""
        if self._locus is None:
            self._factorise()
        return list(self._locus)

    def parameter_divisor(self) -> list:
        """Factors depending only on the parameters that appear in the denominators (the generic system is
        invalid where they vanish)."""
        if self._locus is None:
            self._factorise()
        return list(self._pdiv)

    def _factorise(self):
        comps: dict = {}
        pdiv = {}
        zs = set(self.variables)
        for den in self.denominators():
            for base, e in factor_list(den):
                if not (api.free_symbols(base) & zs):
                    if api.free_symbols(base):
                        pdiv[_normal_poly(base, self.parameters)] = 1
                    continue
                key = _normal_poly(base, self.variables)
                comps[key] = max(comps.get(key, 0), e)
        self._locus = sorted(comps, key=lambda p: (len(api.to_text(p)), api.to_text(p)))
        self._mult = comps
        self._pdiv = sorted(pdiv, key=api.to_text)

    def common_denominator(self) -> Expr:
        """The product of the locus components with their largest multiplicity (a common denominator)."""
        if self._den is None:
            self.singular_locus()
            D = number(1)
            for p in self._locus:
                D = D * p ** self._mult[p]
            self._den = expand(D)
        return self._den

    def numerators(self) -> list:
        """N_i = D A_i (polynomial matrices; D = common_denominator()); denominators left are parameter-only."""
        D = self.common_denominator()
        return [[[together(D * e) for e in row] for row in M] for M in self.A]

    def substitute(self, values: dict) -> "PfaffianSystem":
        """The system with parameter values substituted (exact)."""
        A = [[[together(substitute(e, values)) for e in row] for row in M] for M in self.A]
        B = [[[together(substitute(e, values)) for e in row] for row in M] for M in self.B]
        params = tuple(p for p in self.parameters if p not in values)
        return PfaffianSystem(A=A, variables=self.variables, basis=self.basis, B=B, parameters=params)

    def gauge(self, G) -> "PfaffianSystem":
        """The system for Y' = G Y: A_i' = G A_i G^(-1) + (d_i G) G^(-1) (G an invertible matrix of functions)."""
        Gi = _mat_inv(G)
        z = self.variables
        A = []
        for i in range(self.nvars):
            M = _mat_mul(_mat_mul(G, self.A[i]), Gi)
            dG = [[together(diff(e, z[i])) for e in row] for row in G]
            M2 = _mat_mul(dG, Gi)
            A.append([[together(M[a][b] + M2[a][b]) for b in range(self.rank)] for a in range(self.rank)])
        return PfaffianSystem.from_matrices(A, z, basis=[f"gauge[{k}]" for k in range(self.rank)],
                                            parameters=self.parameters)

    # ---- residues and local exponents
    def residue(self, component: Expr, point=None) -> list:
        """The residue matrix R of the connection sum A_i dz_i along the component f = 0 at a point of it
        (R = (f A_i)|_{f=0} / (df/dz_i) for an i with df/dz_i != 0); its eigenvalues are the local exponents
        along the component (constant on the smooth part)."""
        f = E(component)
        z = self.variables
        if point is None:
            point = _rational_point(f, z)
        vals = dict(zip(z, point))
        for i in range(self.nvars):
            df = together(substitute(diff(f, z[i]), vals))
            if df == 0:
                continue
            R = []
            for row in self.A[i]:
                out = []
                for e in row:
                    g = together(f * e)
                    num, den = fraction(g)
                    dv = together(substitute(den, vals))
                    if dv == 0:
                        raise UnsupportedDomainError("residue: not a simple pole along the component at this point "
                                                     "(choose another point)")
                    out.append(together(substitute(num, vals) / dv / df))
                R.append(out)
            return R
        raise UnsupportedDomainError("residue: the component is singular at the chosen point")

    def residue_at_infinity(self, t=None) -> list:
        """d = 2: the residue of the connection along the line at infinity in the chart x = 1/s, y = t/s
        (A_s = -(A_x + t A_y)/s^2, R = lim_{s -> 0} s A_s at a rational t)."""
        if self.nvars != 2:
            raise UnsupportedDomainError("residue_at_infinity: two variables only")
        x, y = self.variables
        s_, t_ = api.symbols("sInf tInf")
        tval = E(t) if t is not None else api.rational(3, 7)
        sub = {x: 1 / s_, y: tval / s_}
        R = []
        for a in range(self.rank):
            row = []
            for b in range(self.rank):
                e = together(-s_ * substitute(self.A[0][a][b] + tval * self.A[1][a][b], sub) / s_ ** 2)
                num, den = fraction(e)
                dv = together(substitute(den, {s_: 0}))
                if dv == 0:
                    raise UnsupportedDomainError("residue_at_infinity: not a simple pole at infinity in this chart")
                row.append(together(substitute(num, {s_: 0}) / dv))
            R.append(row)
        return R


def _mat_inv(G):
    """Inverse of a small matrix of expressions by Gauss-Jordan."""
    n = len(G)
    M = [[E(G[i][j]) for j in range(n)] + [number(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if together(M[r][c]) != 0), None)
        if p is None:
            raise UnsupportedDomainError("gauge: singular matrix")
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [together(e / piv) for e in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [together(M[r][k] - f * M[c][k]) for k in range(2 * n)]
    return [row[n:] for row in M]


def _normal_poly(p: Expr, gens) -> Expr:
    """p divided by the leading coefficient of its expansion (a canonical representative up to constants)."""
    p = expand(E(p))
    cs = api.coefficients(p, list(gens)) if gens else {(): p}
    if not cs:
        return p
    key = max(cs, key=lambda k: (sum(int(x) for x in k), tuple(int(x) for x in k)))
    lc = cs[key]
    if api.free_symbols(lc) & set(gens):
        return p
    return expand(together(p / lc))


def _rational_point(f: Expr, z) -> tuple:
    """A rational point of the hypersurface f = 0 (d = 1 or 2; lines and conics with a rational point), avoiding
    the coordinate hyperplanes when possible."""
    trial = [Fraction(1, 3), Fraction(-1, 2), Fraction(2, 7), Fraction(-3, 5), Fraction(5, 11), Fraction(1, 4),
             Fraction(4, 9), Fraction(9, 16)]
    d = len(z)
    if d == 1:
        cs = api.coefficients(expand(f), [z[0]])
        if len(cs) <= 2:
            a = cs.get((1,), number(0))
            b = cs.get((0,), number(0))
            return (together(-b / a),)
        raise UnsupportedDomainError("residue: give the point explicitly")
    best = None
    for t in trial:
        for k in range(d):
            others = {z[j]: api.rational((t * (j + 1)).numerator, (t * (j + 1)).denominator)
                      for j in range(d) if j != k}
            g = expand(substitute(f, others))
            cs = api.coefficients(g, [z[k]])
            deg = max((int(key[0]) for key in cs), default=0)
            if deg == 1:
                root = together(-cs.get((0,), number(0)) / cs[(1,)])
            elif deg == 2:
                a, b, c = cs[(2,)], cs.get((1,), number(0)), cs.get((0,), number(0))
                disc = together(b * b - 4 * a * c)
                fr = as_fraction(disc)
                if fr is None or fr < 0:
                    continue
                import math
                sn, sd = math.isqrt(fr.numerator), math.isqrt(fr.denominator)
                if sn * sn != fr.numerator or sd * sd != fr.denominator:
                    continue
                root = together((-b + api.rational(sn, sd)) / (2 * a))
            else:
                continue
            pt = [None] * d
            for j in range(d):
                pt[j] = others[z[j]] if j != k else root
            if all(as_fraction(v) not in (None, 0) for v in pt):
                return tuple(pt)
            best = best or tuple(pt)
    if best is not None:
        return best
    # conics x = t^2, y = (1 - t)^2 type: try a parametrisation by square roots of rationals
    raise UnsupportedDomainError("residue: cannot find a rational point on the component; pass point=")


# ============================================================================================== Horn series


def _lin_factor(base: Expr, ns: tuple):
    """(ell, alpha, lead) with base = lead * (alpha + ell . n), ell integer, or None."""
    p = expand(E(base))
    cs = api.coefficients(p, list(ns))
    ell = [0] * len(ns)
    alpha = number(0)
    for key, c in cs.items():
        k = [int(x) for x in key]
        s = sum(k)
        if s == 0:
            alpha = c
        elif s == 1:
            ell[k.index(1)] = c
        else:
            return None
    lead = None
    for c in ell:
        if c != 0:
            lead = c
            break
    if lead is None:
        return None
    ints = []
    for c in ell:
        fr = as_fraction(together(c / lead))
        if fr is None or fr.denominator != 1:
            return None
        ints.append(int(fr))
    if any(x < 0 for x in ints):
        if all(x <= 0 for x in ints):
            ints = [-x for x in ints]
            lead = -lead
        else:
            return None
    return tuple(ints), together(alpha / lead), lead


def pochhammer_structure(ratios: list, ns: tuple):
    """Write c_n = prod_j (alpha_j)_{l_j . n} / prod_k (beta_k)_{m_k . n} * prod_i kappa_i^{n_i} from the ratios
    c_{n+e_i}/c_n (``ratios[i]``, rational in the index symbols ``ns``): returns (num, den, kappa) with num/den
    lists of (alpha, ell) and kappa the constant factors, or None when the ratios are not of this
    Pochhammer-product form with 0/1 index vectors (the certified tail bound of horn_sum needs that form)."""
    d = len(ns)
    per = []
    for i, r in enumerate(ratios):
        P, Q = fraction(together(E(r)))
        lead = number(1)
        nums, dens = {}, {}
        for side, poly, sgn in (("n", P, 1), ("d", Q, -1)):
            for base, e in factor_list(poly):
                if not (api.free_symbols(base) & set(ns)):
                    lead = lead * base ** (e * sgn)
                    continue
                lf = _lin_factor(base, ns)
                if lf is None:
                    return None
                ell, alpha, lc = lf
                if ell[i] != 1 or any(x not in (0, 1) for x in ell):
                    return None
                lead = lead * lc ** (e * sgn)
                tgt = nums if side == "n" else dens
                key = (ell, alpha)
                tgt[key] = tgt.get(key, 0) + e
        per.append((nums, dens, together(lead)))
    num, den = {}, {}
    for i, (nums, dens, _) in enumerate(per):
        for tgt, src in ((num, nums), (den, dens)):
            for (ell, alpha), e in src.items():
                # find a structurally equal key (alpha compared exactly)
                k = next((kk for kk in tgt if kk[0] == ell and together(kk[1] - alpha) == 0), None)
                if k is None:
                    tgt[(ell, alpha)] = e
                elif tgt[k] != e:
                    return None
    # consistency: the factor of (alpha)_{l.n} must appear in ratio i for every i with l_i = 1
    for i, (nums, dens, _) in enumerate(per):
        for tgt, src in ((num, nums), (den, dens)):
            for (ell, alpha), e in tgt.items():
                if ell[i] != 1:
                    continue
                k = next((kk for kk in src if kk[0] == ell and together(kk[1] - alpha) == 0), None)
                if k is None or src[k] != e:
                    return None
    numl = [(alpha, ell) for (ell, alpha), e in num.items() for _ in range(e)]
    denl = [(alpha, ell) for (ell, alpha), e in den.items() for _ in range(e)]
    kappa = [p[2] for p in per]
    return numl, denl, kappa


_GB_CACHE: dict = {}
_PF_CACHE: dict = {}


class HornSeries:
    """F(z) = base * sum_n c_n z^n with c_0 = 1 and c_{n+e_i}/c_n = ratio[i](n) (see the module docstring).

    ``parameters``: symbols that are parameters (default: every free symbol of the ratios other than the indices);
    ``values``: optional {parameter: exact number} used by the numerics. ``name`` is for display.
    """

    def __init__(self, indices, variables, ratios, base=1, parameters=None, name="", values=None):
        self.indices = tuple(indices)
        self.variables = tuple(variables)
        self.d = len(self.indices)
        if len(self.variables) != self.d:
            raise UnsupportedDomainError("horn_series: one variable per summation index")
        if isinstance(ratios, dict):
            ratios = [ratios[n] for n in self.indices]
        self.ratios = [together(E(r)) for r in ratios]
        if len(self.ratios) != self.d:
            raise UnsupportedDomainError("horn_series: one coefficient ratio per index")
        self.base = E(base)
        if parameters is None:
            fs = set()
            for r in self.ratios:
                fs |= api.free_symbols(r)
            fs -= set(self.indices)
            parameters = sorted(fs, key=api.to_text)
        self.parameters = tuple(parameters)
        self.values = dict(values or {})
        self.name = name
        self._gb = None
        self._pf = None
        for i, r in enumerate(self.ratios):
            P, Q = fraction(r)
            if together(substitute(Q, {self.indices[i]: -1})) != 0:
                raise UnsupportedDomainError(
                    f"horn_series: the denominator of ratio {i + 1} must vanish at n_{i + 1} = -1 (a factor "
                    f"(n_{i + 1} + 1), i.e. c_n with 1/n_{i + 1}!); multiply the ratio and rescale the variable")

    def __repr__(self):
        nm = self.name or "HornSeries"
        return f"{nm}(ratios={[api.to_text(r) for r in self.ratios]}, variables={[api.to_text(v) for v in self.variables]})"

    # ---- coefficients
    def coefficient(self, n) -> Expr:
        """c_n (with the base coefficient)."""
        n = tuple(int(k) for k in n)
        c = self.base
        cur = [0] * self.d
        for i in range(self.d):
            for k in range(n[i]):
                vals = {self.indices[j]: cur[j] for j in range(self.d)}
                c = c * substitute(self.ratios[i], vals)
                cur[i] += 1
        return together(c)

    def series(self, order: int) -> Expr:
        """The truncated series sum_{|n| <= order} c_n z^n."""
        out = number(0)
        for n in itertools.product(range(order + 1), repeat=self.d):
            if sum(n) > order:
                continue
            mono = number(1)
            for zi, e in zip(self.variables, n):
                mono = mono * zi ** e
            out = out + self.coefficient(n) * mono
        return out

    # ---- operators
    def annihilators(self) -> list:
        """The Horn operators L_i = Q_i(theta - e_i) - z_i P_i(theta) as ThetaOps."""
        out = []
        ns = self.indices
        for i, r in enumerate(self.ratios):
            P, Q = fraction(r)
            Qs = expand(substitute(Q, {ns[i]: ns[i] - 1}))
            terms: dict = {}
            for key, c in api.coefficients(Qs, list(ns)).items():
                k = tuple(int(x) for x in key)
                terms[k] = terms.get(k, number(0)) + c
            for key, c in api.coefficients(expand(P), list(ns)).items():
                k = tuple(int(x) for x in key)
                terms[k] = terms.get(k, number(0)) - self.variables[i] * c
            out.append(ThetaOp(_ThetaRing.clean(terms), self.variables))
        return out

    def groebner(self) -> list:
        """The reduced Groebner basis (grevlex, theta_1 > theta_2 > ...) of the left ideal of the annihilators."""
        if self._gb is None:
            key = self._key()
            hit = _GB_CACHE.get(key)
            if hit is None:
                R = _ThetaRing(self.variables)
                G = R.groebner([op.terms for op in self.annihilators()])
                hit = (G, sorted(R.divisor.values(), key=api.to_text))
                if len(_GB_CACHE) > 128:
                    _GB_CACHE.clear()
                _GB_CACHE[key] = hit
            self._gb = [ThetaOp(g, self.variables) for g in hit[0]]
            self.groebner_divisor = hit[1]
        return self._gb

    def _key(self):
        return (tuple(api.to_text(r) for r in self.ratios), tuple(api.to_text(v) for v in self.variables))

    def standard_monomials(self) -> list:
        lms = [g.leading_monomial for g in self.groebner()]
        bounds = []
        for i in range(self.d):
            pure = [lm[i] for lm in lms if all(lm[j] == 0 for j in range(self.d) if j != i) and lm[i] > 0]
            if not pure:
                raise NoCertifiedMethod(f"horn: the ideal is not holonomic of finite rank (no pure power of theta_{i + 1} "
                                        "among the leading monomials)")
            bounds.append(min(pure))
        std = [a for a in itertools.product(*[range(b) for b in bounds]) if not any(_divides(lm, a) for lm in lms)]
        return sorted(std, key=_grevlex)

    @property
    def rank(self) -> int:
        return len(self.standard_monomials())

    def pfaffian(self) -> PfaffianSystem:
        """The Pfaffian system for Y = (theta^s F) over the standard monomials s."""
        if self._pf is None and self._key() in _PF_CACHE:
            self._pf = _PF_CACHE[self._key()]
        if self._pf is None:
            R = _ThetaRing(self.variables)
            G = [g.terms for g in self.groebner()]
            std = self.standard_monomials()
            pos = {s: k for k, s in enumerate(std)}
            B = []
            for i in range(self.d):
                M = []
                for s in std:
                    e = tuple(s[j] + (1 if j == i else 0) for j in range(self.d))
                    nf = R.reduce({e: number(1)}, G)
                    row = [number(0)] * len(std)
                    for a, c in nf.items():
                        if a not in pos:
                            raise UnsupportedDomainError("horn: normal form outside the standard monomials")
                        row[pos[a]] = c
                    M.append(row)
                B.append(M)
            A = [[[together(e / self.variables[i]) for e in row] for row in B[i]] for i in range(self.d)]
            self._pf = PfaffianSystem(A=A, variables=self.variables, basis=std, B=B, parameters=self.parameters)
            if len(_PF_CACHE) > 128:
                _PF_CACHE.clear()
            _PF_CACHE[self._key()] = self._pf
        return self._pf

    # ---- resonance diagnostics (HGE-1 §9.3)
    def rank_at(self, values: dict) -> int | None:
        """The holonomic rank of the Horn system at a specific parameter point (exact Groebner basis with the values
        substituted); None when the specialised ideal is not of finite rank."""
        H = self.specialize(values)
        try:
            return H.rank
        except NoCertifiedMethod:
            return None

    def specialize(self, values: dict) -> "HornSeries":
        vals = {E(k) if not isinstance(k, Expr) else k: E(v) for k, v in values.items()}
        ratios = [together(substitute(r, vals)) for r in self.ratios]
        params = tuple(p for p in self.parameters if p not in vals)
        return HornSeries(self.indices, self.variables, ratios, base=substitute(self.base, vals), parameters=params,
                          name=self.name, values={})

    def local_exponents(self, component=None, point=None) -> dict:
        """{component: [exponents]} from the eigenvalues of the residue matrices (exact when the characteristic
        polynomial splits into linear factors over Q(parameters); otherwise the factor itself is listed). Two
        variables: also "infinity" (the line at infinity, chart x = 1/s, y = t/s). The exponents are those of the
        vector Y = (theta^s F) and are defined modulo integers (another lattice, e.g. (F, F_x, F_y), shifts them by
        integers: for F1 along x = 1 this gives c - a - b1 - 1 for the classical c - a - b1); the local monodromy
        eigenvalues exp(2 pi i lambda) and the resonance conditions are unaffected. A component where the theta-basis
        is not logarithmic is reported as "unavailable: ..."."""
        S = self.pfaffian()
        comps = [E(component)] if component is not None else S.singular_locus()
        out = {}
        lam = api.symbol("lambdaExponent")
        if component is None and self.d == 2:
            comps = list(comps) + ["infinity"]
        for f in comps:
            try:
                R = S.residue_at_infinity() if f == "infinity" else S.residue(f, point)
            except UnsupportedDomainError as e:
                out[f] = f"unavailable: {e}"
                continue
            cp = _charpoly(R, lam)
            exps = []
            for base, e in factor_list(cp):
                if not depends(base, lam):
                    continue
                cs = api.coefficients(expand(base), [lam])
                deg = max(int(k[0]) for k in cs)
                if deg == 1:
                    root = together(-cs.get((0,), number(0)) / cs[(1,)])
                    exps.extend([root] * e)
                else:
                    exps.extend([base] * e)
            out[f] = exps
        return out

    def resonant_locus(self) -> dict:
        """Where the generic statements fail: ``divisor`` (parameter factors in the generic Pfaffian matrices),
        ``groebner_divisor`` (parameter factors divided out while computing the generic Groebner basis: there the
        Horn system itself may change rank, see ``rank_at``; the generic Pfaffian system stays valid for F wherever
        its matrices are finite, by continuity in the parameters),
        ``exponent_differences`` ({component: [lambda_i - lambda_j]}: logarithms / non-diagonalisable local
        monodromy can occur where a difference is an integer), ``conditions`` (the distinct non-constant
        differences, each to be read as "is an integer")."""
        S = self.pfaffian()
        ex = self.local_exponents()
        diffs = {}
        conds = []
        for f, lams in ex.items():
            if isinstance(lams, str):
                continue
            lin = [l for l in lams if not (api.free_symbols(l) & {api.symbol("lambdaExponent")})]
            ds = []
            for a, b in itertools.combinations(lin, 2):
                dd = together(a - b)
                ds.append(dd)
                if api.free_symbols(dd) and not any(together(dd - c) == 0 or together(dd + c) == 0 for c in conds):
                    conds.append(dd)
            diffs[f] = ds
        self.groebner()
        return {"divisor": S.parameter_divisor(), "groebner_divisor": list(_GB_CACHE.get(self._key(), (None, getattr(self, "groebner_divisor", [])))[1]),
                "exponent_differences": diffs, "conditions": conds, "exponents": ex}

    # ---- convergence (Horn's theorem)
    def phi(self) -> list:
        """The homogeneous limits Phi_i(mu) = lim_t P_i(t mu)/Q_i(t mu) as expressions in the index symbols."""
        out = []
        t = api.symbol("tHornLimit")
        for r in self.ratios:
            P, Q = fraction(r)
            sP = {n: t * n for n in self.indices}
            Pt = expand(substitute(P, sP))
            Qt = expand(substitute(Q, sP))
            dp = max(int(k[0]) for k in api.coefficients(Pt, [t])) if Pt != 0 else -1
            dq = max(int(k[0]) for k in api.coefficients(Qt, [t]))
            if dp < dq:
                out.append(number(0))
                continue
            if dp > dq:
                out.append(None)   # divergent in this direction
                continue
            out.append(together(api.coefficients(Pt, [t])[(dp,)] / api.coefficients(Qt, [t])[(dq,)]))
        return out

    def in_convergence_region(self, point, samples: int = 4000):
        """True when |z| is inside Horn's domain of absolute convergence, False when outside, None on (or within
        sampling resolution of) the boundary. Phi_i exact, evaluated in floating point at directions sampled on the
        open simplex (d = 2: a grid of ``samples`` points; d >= 3: a coarser grid); the axis conditions
        |z_i| < 1/|Phi_i(e_i)| use directions next to the vertices (Phi_i may be 0/0 on a face)."""
        ph = self.phi()
        if any(p is None for p in ph):
            return False
        r = [abs(complex(_num(v))) for v in point]
        funcs = []
        for p in ph:
            p = together(substitute(p, self.values)) if self.values else p
            if p == 0:
                funcs.append(None)
                continue
            num, den = fraction(p)
            funcs.append((_poly_func(num, self.indices), _poly_func(den, self.indices)))

        def rho(i, mu):
            if funcs[i] is None:
                return float("inf")
            nv, dv = abs(funcs[i][0](mu)), abs(funcs[i][1](mu))
            if dv == 0:
                return 0.0
            return float("inf") if nv == 0 else dv / nv

        eps = 1e-9
        for i in range(self.d):
            mu = [eps / self.d] * self.d
            mu[i] = 1 - eps
            ri = rho(i, mu)
            if r[i] >= ri * (1 + 1e-9):
                return False
            if r[i] >= ri * (1 - 1e-9):
                return None
        worst = float("inf")
        for mu in _simplex_grid(self.d, samples):
            if min(mu) <= 0:
                continue
            m = min((r[i] / rho(i, mu)) if rho(i, mu) not in (0.0, float("inf")) else
                    (0.0 if rho(i, mu) == float("inf") else float("inf")) for i in range(self.d))
            if m >= 1 + 1e-9:
                return False
            worst = min(worst, 1 - m)
        return True if worst > 1e-6 else None

    def pochhammer(self):
        """``pochhammer_structure`` of the ratios: (num, den, kappa) or None."""
        return pochhammer_structure(self.ratios, self.indices)

    def with_values(self, **values) -> "HornSeries":
        out = HornSeries(self.indices, self.variables, self.ratios, self.base, self.parameters, self.name,
                         {**self.values, **{api.symbol(k): E(v) for k, v in values.items()}})
        out._gb, out._pf = self._gb, self._pf
        return out


def _poly_func(p: Expr, gens):
    """A float evaluator of a polynomial with numeric coefficients in ``gens``."""
    terms = []
    for key, c in api.coefficients(api.expand(p), list(gens)).items():
        terms.append((tuple(int(k) for k in key), complex(_num(c))))

    def f(mu):
        out = 0j
        for ex, c in terms:
            t = c
            for m, e in zip(mu, ex):
                t *= m ** e
            out += t
        return out
    return f


def _simplex_grid(d: int, samples: int) -> list:
    if d == 1:
        return [[1.0]]
    if d == 2:
        return [[k / samples, 1 - k / samples] for k in range(samples + 1)]
    n = max(2, int(round(samples ** (1 / (d - 1)))))
    out = []
    for c in itertools.product(range(n + 1), repeat=d - 1):
        if sum(c) <= n:
            out.append([x / n for x in c] + [(n - sum(c)) / n])
    return out


def _num(v):
    """A Python complex/float for an exact number (Expr, Fraction, int, float, complex, QQi)."""
    if isinstance(v, (int, float, complex)):
        return v
    if isinstance(v, Fraction):
        return float(v)
    if hasattr(v, "re") and hasattr(v, "im") and not isinstance(v, Expr):
        return complex(float(v.re), float(v.im))
    e = E(v)
    fr = as_fraction(e)
    if fr is not None:
        return float(fr)
    b = api.evaluate(e, backend="arb", digits=20)
    return complex(float(b.real), float(b.imag or 0))


def _charpoly(R, lam) -> Expr:
    n = len(R)
    M = [[(lam if i == j else 0) - R[i][j] for j in range(n)] for i in range(n)]
    return together(_det(M))


def _det(M) -> Expr:
    n = len(M)
    if n == 1:
        return E(M[0][0])
    if n == 2:
        return E(M[0][0]) * M[1][1] - E(M[0][1]) * M[1][0]
    out = number(0)
    for j in range(n):
        if M[0][j] == 0:
            continue
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        out = out + (-1) ** j * E(M[0][j]) * _det(minor)
    return expand(out)


# ============================================================================================== constructors


def horn_series(indices, variables, coefficient_ratio, base_coefficient=1, parameters=None, name="") -> HornSeries:
    """A Horn series from its coefficient ratios (HGE-1 §11.1):

        H = horn_series(indices=[m, n], variables=[x, y],
                        coefficient_ratio={m: (a + m + n)*(b1 + m)/((c + m + n)*(m + 1)),
                                           n: (a + m + n)*(b2 + n)/((c + m + n)*(n + 1))})   # Appell F1
    """
    return HornSeries(indices, variables, coefficient_ratio, base=base_coefficient, parameters=parameters, name=name)


def horn_pfaffian_system(H: HornSeries) -> PfaffianSystem:
    """The Pfaffian system of a Horn series (``H.pfaffian()``)."""
    return H.pfaffian()


def _syms(names):
    return api.symbols(names)


def _family(kind, params, variables, ratios_fn, pnames):
    m, n = api.symbols("m n")
    ps = list(params)
    sym = [api.symbol(s) for s in pnames]
    ratios = ratios_fn(m, n, *sym)
    H = HornSeries((m, n), variables, ratios, parameters=tuple(sym), name=kind)
    vals = {s: E(v) for s, v in zip(sym, ps) if v is not None}
    H.values = vals
    H.family = kind
    H.family_parameters = tuple(E(v) if v is not None else s for s, v in zip(sym, ps))
    return H


def _vars(x, y):
    xs = x if isinstance(x, Expr) and x.kind == "symbol" else api.symbol("x")
    ys = y if isinstance(y, Expr) and y.kind == "symbol" else api.symbol("y")
    return (xs, ys)


def appell_f1(a=None, b1=None, b2=None, c=None, x=None, y=None) -> HornSeries:
    """Appell F1(a; b1, b2; c; x, y) = sum (a)_{m+n} (b1)_m (b2)_n / ((c)_{m+n} m! n!) x^m y^n (DLMF 16.13.1);
    rank 3, singular locus x y (x - 1)(y - 1)(x - y) = 0, convergence max(|x|, |y|) < 1. Parameters left as None
    stay symbolic (a, b1, b2, c)."""
    return _family("AppellF1", (a, b1, b2, c), _vars(x, y),
                   lambda m, n, a, b1, b2, c: [(a + m + n) * (b1 + m) / ((c + m + n) * (m + 1)),
                                               (a + m + n) * (b2 + n) / ((c + m + n) * (n + 1))],
                   ("a", "b1", "b2", "c"))


def appell_f2(a=None, b1=None, b2=None, c1=None, c2=None, x=None, y=None) -> HornSeries:
    """Appell F2(a; b1, b2; c1, c2; x, y) = sum (a)_{m+n} (b1)_m (b2)_n / ((c1)_m (c2)_n m! n!) x^m y^n
    (DLMF 16.13.2); rank 4, convergence |x| + |y| < 1."""
    return _family("AppellF2", (a, b1, b2, c1, c2), _vars(x, y),
                   lambda m, n, a, b1, b2, c1, c2: [(a + m + n) * (b1 + m) / ((c1 + m) * (m + 1)),
                                                    (a + m + n) * (b2 + n) / ((c2 + n) * (n + 1))],
                   ("a", "b1", "b2", "c1", "c2"))


def appell_f3(a1=None, a2=None, b1=None, b2=None, c=None, x=None, y=None) -> HornSeries:
    """Appell F3(a1, a2; b1, b2; c; x, y) = sum (a1)_m (a2)_n (b1)_m (b2)_n / ((c)_{m+n} m! n!) x^m y^n
    (DLMF 16.13.3); rank 4, convergence max(|x|, |y|) < 1, singular locus x y (x-1)(y-1)(x y - x - y) = 0."""
    return _family("AppellF3", (a1, a2, b1, b2, c), _vars(x, y),
                   lambda m, n, a1, a2, b1, b2, c: [(a1 + m) * (b1 + m) / ((c + m + n) * (m + 1)),
                                                    (a2 + n) * (b2 + n) / ((c + m + n) * (n + 1))],
                   ("a1", "a2", "b1", "b2", "c"))


def appell_f4(a=None, b=None, c1=None, c2=None, x=None, y=None) -> HornSeries:
    """Appell F4(a, b; c1, c2; x, y) = sum (a)_{m+n} (b)_{m+n} / ((c1)_m (c2)_n m! n!) x^m y^n (DLMF 16.13.4);
    rank 4, convergence sqrt|x| + sqrt|y| < 1, singular locus x y ((1 - x - y)^2 - 4 x y) = 0."""
    return _family("AppellF4", (a, b, c1, c2), _vars(x, y),
                   lambda m, n, a, b, c1, c2: [(a + m + n) * (b + m + n) / ((c1 + m) * (m + 1)),
                                               (a + m + n) * (b + m + n) / ((c2 + n) * (n + 1))],
                   ("a", "b", "c1", "c2"))


def lauricella_fd(a=None, b=None, c=None, variables=None, d: int | None = None) -> HornSeries:
    """Lauricella F_D^(d)(a; b_1..b_d; c; z_1..z_d) = sum (a)_{|n|} prod (b_i)_{n_i} / ((c)_{|n|} prod n_i!) z^n
    (DLMF 19.15 / Srivastava-Karlsson); rank d + 1, convergence max |z_i| < 1. ``b`` a list (entries may be None)."""
    if d is None:
        d = len(b) if b is not None else (len(variables) if variables is not None else 3)
    b = list(b) if b is not None else [None] * d
    ns = api.symbols(" ".join(f"n{i + 1}" for i in range(d)))
    if d == 1:
        ns = (ns,) if not isinstance(ns, tuple) else ns
    zs = tuple(variables) if variables is not None else tuple(api.symbol(f"z{i + 1}") for i in range(d))
    sa, sc = api.symbol("a"), api.symbol("c")
    sb = [api.symbol(f"b{i + 1}") for i in range(d)]
    tot = sum(ns, number(0))
    ratios = [(sa + tot) * (sb[i] + ns[i]) / ((sc + tot) * (ns[i] + 1)) for i in range(d)]
    H = HornSeries(ns, zs, ratios, parameters=(sa, *sb, sc), name=f"LauricellaFD{d}")
    vals = {}
    for s, v in zip((sa, *sb, sc), (a, *b, c)):
        if v is not None:
            vals[s] = E(v)
    H.values = vals
    H.family = "LauricellaFD"
    return H

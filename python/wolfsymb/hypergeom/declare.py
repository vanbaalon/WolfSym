"""Family declarations (HG-04): one declaration generates the series, the recurrence, the θ-ODE, the local
exponents, the generic rank and the exceptional divisors, so they cannot drift apart (HGE §5.1, plan §0.5).

A ``Family`` is t0 * sum_k c_k X^k with c_0 = 1 and the term ratio c_{k+1}/c_k = P(k)/Q(k) (P, Q monic
polynomials in k over Q(parameters)); X = lambda * z^m is the hypergeometric argument. When P and Q split
into linear factors the family is a pFq,

    pFq(a; b; X) = sum_k prod (a_i)_k / (k! prod (b_j)_k) X^k,  P = prod (k + a_i), Q = (k + 1) prod (k + b_j),

and its parameter shifts are contiguity operators (shifts.py). ``regularized=True`` divides by prod Γ(b_j)
(the pFq~ of DLMF 16.2.5 / 15.2.2), which is entire in the lower parameters.

    F = hyper_family([a, b], [c], z)            # 2F1(a, b; c; z)
    F.annihilator()                             # θ(θ + c - 1) - z (θ + a)(θ + b)
    F.recurrence(), F.coefficient(3), F.series(4), F.system().exponents
    G = Family.from_ratio((n + s)**2 * z / ((n + 1)*(n + 2*s)), n, z, parameters=[s])   # a user family

Until the heads hypergeometric2F1, ... exist, families are the symbolic stand-in; ``as_family`` accepts
heads (and Families, and (a_list, b_list, z) tuples) so the HG2 functions work on both.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from .. import api
from ..api import Expr, expand, fraction, number, substitute
from ..errors import ParameterPole, UnsupportedDomainError
from .system import (Divisor, HolonomicSystem, ThetaOperator, E, T, as_fraction, depends, factor_list,
                     free, integer_value, is_zero, poly_coeffs, poly_degree, to_mp)

__all__ = ["Family", "hyper_family", "as_family", "annihilator", "poch", "SeriesCertificate",
           "Recurrence"]

_HEADS = {"hypergeometric0F1": (0, 1, False), "hypergeometric0F1Regularized": (0, 1, True),
          "hypergeometric1F1": (1, 1, False), "hypergeometric1F1Regularized": (1, 1, True),
          "hypergeometric2F1": (2, 1, False), "hypergeometric2F1Regularized": (2, 1, True)}


# ---------------------------------------------------------------------------------------------- helpers


def poch(x, m: int) -> Expr:
    """The Pochhammer symbol (x)_m = Γ(x + m)/Γ(x) for an integer m of either sign, as a rational
    expression in x."""
    x = E(x)
    m = int(m)
    out = number(1)
    if m >= 0:
        for i in range(m):
            out = out * (x + i)
        return out
    for i in range(1, -m + 1):
        out = out * (x - i)
    return 1 / out


def rgamma(x) -> Expr:
    """1/Γ(x), exactly 0 at the poles x = 0, -1, -2, ..."""
    x = E(x)
    k = integer_value(x)
    if k is not None:
        if k <= 0:
            return number(0)
        f = 1
        for i in range(2, k):
            f *= i
        return api.rational(1, f)
    return 1 / api.gamma(x)


def _linear_root(fac, n):
    """alpha for a factor proportional to (n + alpha) (degree 1 in n), else None; returns (alpha, lc)."""
    cs = poly_coeffs(fac, n)
    if not cs or max(cs) != 1:
        return None
    lc = cs[1]
    if depends(lc, n):
        return None
    return T(cs.get(0, number(0)) / lc), lc


def _split_linear(poly, n):
    """(lead, [alpha_i], [other factors]) with poly = lead * prod (n + alpha_i) * prod others."""
    lead = number(1)
    roots, other = [], []
    for base, e in factor_list(poly):
        if not depends(base, n):
            lead = lead * base ** e
            continue
        lr = _linear_root(base, n)
        if lr is None:
            other.extend([base] * e)
            continue
        alpha, lc = lr
        lead = lead * lc ** e
        roots.extend([alpha] * e)
    return T(lead), roots, other


def _monomial(X, z):
    """(kappa, m) with X = kappa z^m (m a positive integer, kappa free of z), else None."""
    X = T(X)
    if X == z:
        return number(1), 1
    num, den = fraction(X)
    if depends(den, z):
        return None
    cs = poly_coeffs(num, z)
    if len(cs) != 1:
        return None
    (m, c), = cs.items()
    if m <= 0:
        return None
    return T(c / den), m


# ---------------------------------------------------------------------------------------------- recurrence


@dataclass
class Recurrence:
    """The coefficient recurrence Q(k) c_{k+1} = P(k) c_k of a family (c_0 = 1, series sum c_k X^k)."""

    P: Expr
    Q: Expr
    n: Expr
    argument: Expr
    t0: Expr = field(default_factory=lambda: number(1))

    @property
    def ratio(self) -> Expr:
        """c_{k+1}/c_k as a rational function of k (= n)."""
        return T(self.P / self.Q)

    def equation(self, c=None) -> Expr:
        """Q(n) c(n + 1) - P(n) c(n) with a function head c (default ``c``)."""
        c = c or api.function("c", 1)
        n = self.n
        return self.Q * c(n + 1) - self.P * c(n)

    def terms(self, N: int) -> list:
        out = [number(1)]
        for k in range(N - 1):
            q = substitute(self.Q, {self.n: k})
            if is_zero(q):
                raise ParameterPole(f"the recurrence is singular at k = {k}: Q({k}) = 0",
                                    data={"k": k})
            out.append(T(out[-1] * substitute(self.P, {self.n: k}) / q))
        return out

    def __repr__(self):
        return f"Recurrence({api.to_text(self.Q)} c(n+1) = {api.to_text(self.P)} c(n))"


# ---------------------------------------------------------------------------------------------- certificates


@dataclass
class SeriesCertificate:
    """An exact proof that sum_i op_i G_i = 0 for power series G_i = sum rho_i(N) c_N X^N (c_N the
    coefficients of a reference family): the coefficient of X^N, divided by c_N, is a rational function
    E(N) of N; ``identity`` is E(N) after ``together`` (0 for a proof), valid for N >= ``order_bound`` where
    every c_{N-j} is a nonzero multiple of c_N; the coefficients N < order_bound (and the integer N where
    a denominator of E vanishes) are compared directly (``checked``). ``complete`` is True when this covers
    every N (generic parameters, or terminating series checked to their degree); otherwise ``note`` says
    which locus is only covered by continuity in the parameters."""

    identity: Expr
    order_bound: int
    checked: list
    complete: bool
    method: str = "series_coefficients"
    note: str = ""
    statement: str = ""

    @property
    def proved(self) -> bool:
        return self.identity == 0 and all(ok for _, ok in self.checked) and self.complete

    def verify(self) -> bool:
        return self.proved

    def __bool__(self):
        return self.proved

    def __repr__(self):
        st = "proved" if self.proved else "NOT proved"
        return (f"SeriesCertificate({st}: E(N) = {api.to_text(self.identity)} for N >= {self.order_bound}, "
                f"{len(self.checked)} coefficients checked directly{'; ' + self.note if self.note else ''})")


def _nonneg_integer_roots(poly, n) -> list:
    out = []
    for base, _ in factor_list(poly):
        if not depends(base, n):
            continue
        lr = _linear_root(base, n)
        if lr is None:
            continue
        r = as_fraction(-lr[0])
        if r is not None and r.denominator == 1 and r >= 0:
            out.append(int(r))
    return out


# ---------------------------------------------------------------------------------------------- Family


class Family:
    """A hypergeometric family t0 * sum_k c_k X^k with c_{k+1}/c_k = P(k)/Q(k) (see the module docstring).

    Attributes: ``z`` (the variable), ``argument`` X, ``P``, ``Q`` (monic, in ``n``), ``t0``,
    ``regularized``, ``upper``/``lower`` (the pFq parameters when P, Q split, else None),
    ``parameters`` (the declared parameter symbols).
    """

    def __init__(self, P, Q, n, z, argument=None, *, t0=1, regularized=False, upper=None, lower=None,
                 parameters=None, name=None, _user=None):
        self.P, self.Q, self.n, self.z = T(P), T(Q), n, z
        self.argument = T(argument if argument is not None else z)
        self.t0 = T(t0)
        self.regularized = bool(regularized)
        self.upper = tuple(T(a) for a in upper) if upper is not None else None
        self.lower = tuple(T(b) for b in lower) if lower is not None else None
        if parameters is None:
            ps = set()
            for e in (self.P, self.Q, self.t0, self.argument):
                ps |= free(e)
            ps -= {n, z}
            parameters = sorted(ps, key=str)
        self.parameters = tuple(parameters)
        self.name = name
        self._user = _user        # (ratio, t0) of a user declaration, for user-parameter shifts

    # -- constructors
    @classmethod
    def pfq(cls, upper, lower, z, *, argument=None, regularized=False, t0=1, n=None, name=None):
        """pFq(upper; lower; argument) in the variable z (argument defaults to z)."""
        upper = [T(a) for a in upper]
        lower = [T(b) for b in lower]
        z = E(z)
        if argument is None and z.kind != "symbol":
            argument, z = z, _variable_of(z)
        X = T(argument if argument is not None else z)
        used = set()
        for e in upper + lower + [X, E(t0)]:
            used |= {str(s) for s in free(e)}
        if n is None or str(n) in used:
            n = api.symbol(next(s for s in ("n", "k", "hgn", "hgk", "hgnn") if s not in used))
        P = number(1)
        for a in upper:
            P = P * (n + a)
        Q = n + 1
        for b in lower:
            Q = Q * (n + b)
        return cls(expand(P), expand(Q), n, z, X, t0=t0, regularized=regularized, upper=upper, lower=lower,
                   name=name)

    @classmethod
    def from_ratio(cls, ratio, n, z, *, t0=1, parameters=None, name=None):
        """The family whose consecutive terms satisfy term(n + 1)/term(n) = ratio (a rational function of n
        times kappa z^m), with term(0) = t0. A ratio that splits into linear factors in n gives a pFq at
        X = lambda kappa z^m (shifts of the declared parameters then are contiguity shifts)."""
        ratio = T(ratio)
        num, den = fraction(ratio)
        # separate the z-monomial
        zc_num = poly_coeffs(num, z)
        zc_den = poly_coeffs(den, z)
        if len(zc_num) != 1 or len(zc_den) != 1:
            raise UnsupportedDomainError("the term ratio must be a rational function of n times kappa z^m",
                                         hint="declare term(n+1)/term(n) as R(n) * z (or R(n) * c * z^m)")
        (mn, cn), = zc_num.items()
        (md, cd), = zc_den.items()
        m = mn - md
        if m <= 0:
            raise UnsupportedDomainError("the term ratio must contain a positive power of z")
        R = T(cn / cd)
        rn, rd = fraction(R)
        lp, ap, otherp = _split_linear(rn, n)
        lq, bq, otherq = _split_linear(rd, n)
        lam = T(lp / lq)
        P = number(1)
        for a in ap:
            P = P * (n + a)
        for o in otherp:
            P = P * T(o / poly_coeffs(o, n)[poly_degree(o, n)])
        Q = number(1)
        for b in bq:
            Q = Q * (n + b)
        for o in otherq:
            Q = Q * T(o / poly_coeffs(o, n)[poly_degree(o, n)])
        X = T(lam * z ** m)
        upper = lower = None
        if not otherp and not otherq:
            bl = list(bq)
            ones = [i for i, b in enumerate(bl) if b == 1]
            if ones:
                bl.pop(ones[0])
                upper, lower = list(ap), bl
            else:
                upper, lower = list(ap) + [number(1)], bl
                P = P * (n + 1)
                Q = Q * (n + 1)
        if parameters is None:
            ps = (free(ratio) | free(E(t0))) - {n, z}
            parameters = sorted(ps, key=str)
        return cls(expand(P), expand(Q), n, z, X, t0=t0, upper=upper, lower=lower,
                   parameters=parameters, name=name, _user=(ratio, T(t0)))

    # -- Kummer U: a gauged 2F0 family (HG-07 follow-up)
    gauge = None              # "kummer_u": F = const * z^(-a) * 2F0(a, a - b + 1; ; -1/z) with t0 = const * z^(-a)
    _uz = None                # the argument z of U (an expression in the variable, or a number)
    _uconst = None
    _um = 1                   # z = kappa * var^m

    @classmethod
    def kummer_u(cls, a, b, z, *, const=1, n=None):
        """Tricomi's U(a, b, z) as a family: U = z^(-a) 2F0(a, a - b + 1; ; -1/z) (DLMF 13.7.3; the divergent
        2F0 is Borel summable and Borel summation commutes with differentiation and products by rational
        functions, so the contiguity relations of the formal series hold for U). The prefactor t0 = const *
        z^(-a) is a gauge that follows the first upper parameter (shifted() keeps U's normalisation), and the
        operators are those of U itself: annihilator() is Kummer's theta(theta + b - 1) - z (theta + a) and the
        contiguity steps are conjugated by the gauge, so reductions are in U's own jet basis [U, theta U]. Shifts:
        a -> a + 1 is the upper vector (1, 1), b -> b + 1 is (0, -1) (kummer_shift). ``z`` is kappa * var^m or a
        number."""
        z = E(z)
        var = z if z.kind == "symbol" else _variable_of(z)
        m = 1
        if var in free(z):
            mono = _monomial(z, var)
            if mono is None:
                raise UnsupportedDomainError("Kummer U families need an argument kappa * z^m (or a number)")
            m = mono[1]
        a, b = T(a), T(b)
        F = cls.pfq([a, T(a - b + 1)], [], var, argument=T(-1 / z), t0=T(E(const) * z ** (-a)), n=n, name="U")
        F.gauge, F._uz, F._uconst, F._um = "kummer_u", z, T(E(const)), m
        return F

    def kummer_parameters(self):
        """(a, b) of a Kummer-U family."""
        a1, a2 = self.upper
        return a1, T(a1 - a2 + 1)

    @staticmethod
    def kummer_shift(da: int = 0, db: int = 0) -> tuple:
        """The upper-parameter shift vector of U(a + da, b + db, z): (da, da - db)."""
        return (int(da), int(da) - int(db))

    def gauge_step(self, index: int):
        """(c, ratio) for the raising step of upper parameter ``index`` of a gauged family: the step is
        ratio * (theta_X + a_index + c) / a_index applied to F itself (t0 theta_X t0^(-1) = theta_X + c,
        c = -a_1; the prefactor ratio t0'/t0 is 1/z for index 0 and 1 for index 1). For U: index 0 is
        U(a, b) -> U(a + 1, b + 1) = -U'/a (DLMF 13.3.22), index 1 is U(a, b) -> U(a, b - 1)."""
        c = T(-self.upper[0])
        ratio = T(1 / self._uz) if index == 0 else number(1)
        return c, ratio

    # -- basic properties
    @property
    def is_pfq(self) -> bool:
        return self.upper is not None

    @property
    def p(self) -> int:
        return len(self.upper) if self.is_pfq else poly_degree(self.P, self.n)

    @property
    def q(self) -> int:
        return len(self.lower) if self.is_pfq else poly_degree(self.Q, self.n) - 1

    @property
    def rank(self) -> int:
        """Generic rank of the holonomic system (max(p, q + 1) for pFq: the order of the θ-operator)."""
        return self.annihilator().order

    def with_parameters(self, upper=None, lower=None, regularized=None, t0=None) -> "Family":
        if self.gauge is not None:
            up = list(self.upper if upper is None else upper)
            const = self._uconst if t0 is None else T(E(t0) / self._uz ** (-up[0]))
            G = Family.pfq(up, list(self.lower if lower is None else lower), self.z, argument=self.argument,
                           t0=T(const * self._uz ** (-up[0])), n=self.n, name=self.name)
            G.gauge, G._uz, G._uconst, G._um = self.gauge, self._uz, const, self._um
            return G
        return Family.pfq(self.upper if upper is None else upper, self.lower if lower is None else lower,
                          self.z, argument=self.argument,
                          regularized=self.regularized if regularized is None else regularized,
                          t0=self.t0 if t0 is None else t0, n=self.n, name=self.name)

    def shifted(self, shift) -> "Family":
        """The family with pFq parameters shifted by the integer vector ``shift`` (upper then lower)."""
        if not self.is_pfq:
            raise UnsupportedDomainError("parameter shifts need a pFq family (linear factors of the ratio)")
        vec = list(shift)
        if len(vec) != self.p + self.q:
            raise ValueError(f"a shift of a {self.p}F{self.q} family has {self.p + self.q} entries")
        up = [a + int(m) for a, m in zip(self.upper, vec[:self.p])]
        lo = [b + int(m) for b, m in zip(self.lower, vec[self.p:])]
        return self.with_parameters(up, lo)

    def substitute(self, values) -> "Family":
        """The family with parameter values substituted."""
        vals = {k: E(v) for k, v in values.items()}
        if self.gauge is not None:
            a, b = self.kummer_parameters()
            return Family.kummer_u(substitute(a, vals), substitute(b, vals), substitute(self._uz, vals),
                                   const=substitute(self._uconst, vals), n=self.n)
        if self.is_pfq:
            return Family.pfq([substitute(a, vals) for a in self.upper],
                              [substitute(b, vals) for b in self.lower], self.z,
                              argument=substitute(self.argument, vals), regularized=self.regularized,
                              t0=substitute(self.t0, vals), n=self.n, name=self.name)
        return Family(substitute(self.P, vals), substitute(self.Q, vals), self.n, self.z,
                      substitute(self.argument, vals), t0=substitute(self.t0, vals),
                      regularized=self.regularized, name=self.name)

    def regularize(self) -> "Family":
        """The regularized family pFq~ = pFq / prod Γ(b_j) (same parameters)."""
        return self.with_parameters(regularized=True)

    def ordinary(self) -> "Family":
        return self.with_parameters(regularized=False)

    def gamma_factor(self) -> Expr:
        """prod Γ(b_j): ordinary = gamma_factor * regularized."""
        out = number(1)
        for b in self.lower or ():
            out = out * api.gamma(b)
        return out

    def __eq__(self, o):
        return isinstance(o, Family) and self.key() == o.key()

    def __hash__(self):
        return hash(self.key())

    def key(self):
        return (str(self.P), str(self.Q), str(self.argument), str(self.t0), self.regularized,
                tuple(str(a) for a in self.upper or ()), tuple(str(b) for b in self.lower or ()))

    def __repr__(self):
        if self.gauge is not None:
            a, b = self.kummer_parameters()
            pre = "" if self._uconst == 1 else f"{api.to_text(self._uconst)} * "
            return f"{pre}U({api.to_text(a)}, {api.to_text(b)}; {api.to_text(self._uz)})"
        if self.is_pfq:
            pre = "" if self.t0 == 1 else f"{api.to_text(self.t0)} * "
            reg = "~" if self.regularized else ""
            a = ", ".join(api.to_text(x) for x in self.upper)
            b = ", ".join(api.to_text(x) for x in self.lower)
            return f"{pre}{self.p}F{self.q}{reg}([{a}]; [{b}]; {api.to_text(self.argument)})"
        return f"Family(ratio {api.to_text(T(self.P / self.Q))} * X, X = {api.to_text(self.argument)})"

    # -- heads
    def head(self):
        """The function as an expression with the C++ heads (hypergeometric2F1, ...), or None while the
        heads are not available."""
        if not self.is_pfq:
            return None
        if self.gauge is not None:
            a, b = self.kummer_parameters()
            return self._uconst * api.hypergeometricU(a, b, self._uz)
        import wolfsymb
        reg = "Regularized" if self.regularized else ""
        name = f"hypergeometric{self.p}F{self.q}{reg}"
        X = self.argument
        try:
            if (self.p, self.q) in ((0, 1), (1, 1), (2, 1)) and hasattr(wolfsymb, name):
                h = getattr(wolfsymb, name)(*self.upper, *self.lower, X)
            elif hasattr(wolfsymb, "hypergeometricPFQ" + reg):
                h = getattr(wolfsymb, "hypergeometricPFQ" + reg)(list(self.upper), list(self.lower), X)
            else:
                return None
        except Exception:  # noqa: BLE001
            return None
        return self.t0 * h

    # -- coefficients, series, recurrence
    def coefficient(self, k: int) -> Expr:
        """The exact coefficient of X^k (times t0): prod (a)_k/(k! prod (b)_k), or with 1/Γ(b + k) for the
        regularized family. Raises ParameterPole when a lower parameter makes it infinite."""
        k = int(k)
        if self.is_pfq:
            num = number(1)
            for a in self.upper:
                num = num * poch(a, k)
            if num == 0 or T(num) == 0:
                return number(0)
            fact = 1
            for i in range(2, k + 1):
                fact *= i
            if self.regularized:
                # 1/Γ(b + k) = 1/(Γ(b) (b)_k) when (b)_k != 0 (a common factor 1/Γ(b) for all k)
                out = T(num / number(fact))
                for b in self.lower:
                    pb = T(poch(b, k))
                    out = out * (rgamma(b) / pb if pb != 0 else rgamma(b + k))
                return T(self.t0 * out)
            den = number(fact)
            for b in self.lower:
                pb = T(poch(b, k))
                if pb == 0:
                    raise ParameterPole(f"the coefficient of X^{k} has a pole: ({api.to_text(b)})_{k} = 0",
                                        data={"k": k, "lower": api.to_text(b)},
                                        hint="use the regularized family (regularized=True) or hyper_laurent")
                den = den * pb
            return T(self.t0 * num / den)
        c = number(1)
        for i in range(k):
            q = substitute(self.Q, {self.n: i})
            if is_zero(q):
                raise ParameterPole(f"the term ratio has a pole at k = {i}", data={"k": i})
            c = T(c * substitute(self.P, {self.n: i}) / q)
        return T(self.t0 * c)

    def coefficients(self, N: int) -> list:
        """[coefficient(0), ..., coefficient(N - 1)] (incrementally)."""
        if self.is_pfq and self.regularized:
            return [self.coefficient(k) for k in range(N)]
        out = []
        c = self.t0
        for k in range(N):
            if k:
                q = substitute(self.Q, {self.n: k - 1})
                p = substitute(self.P, {self.n: k - 1})
                if is_zero(p):
                    out.extend([number(0)] * (N - k))
                    return out
                if is_zero(q):
                    return [self.coefficient(j) for j in range(N)]
                c = T(c * p / q)
            out.append(c)
        return out

    def series(self, order: int = 6) -> Expr:
        """The truncated series sum_{k < order} c_k X^k as an expression in z."""
        X = self.argument
        return sum((c * X ** k for k, c in enumerate(self.coefficients(order))), number(0))

    def recurrence(self) -> Recurrence:
        """The coefficient recurrence Q(k) c_{k+1} = P(k) c_k (shared by the ordinary and regularized
        families; the regularized one starts from c_0 = 1/prod Γ(b))."""
        return Recurrence(self.P, self.Q, self.n, self.argument, self.coefficient(0))

    def term_ratio(self) -> Expr:
        """c_{k+1} X^(k+1)/(c_k X^k) = P(k)/Q(k) * X."""
        return T(self.P / self.Q * self.argument)

    def terminates(self):
        """The degree K when the series is a polynomial of degree K in X (an upper parameter -K), else None."""
        if self.is_pfq:
            ks = [integer_value(a) for a in self.upper]
            ks = [-k for k in ks if k is not None and k <= 0]
            return min(ks) if ks else None
        roots = _nonneg_integer_roots(self.P, self.n)
        return min(roots) if roots else None

    # -- operator and system
    def annihilator(self, variable=None) -> ThetaOperator:
        """The θ-operator L with L F = 0 (HGE §5.1): Q(θ - 1) - X P(θ) when Q(-1) = 0 (pFq:
        θ prod (θ + b_j - 1) - X prod (θ + a_i)), else θ (Q(θ - 1) - X P(θ)). θ = z d/dz in the variable z
        of the family (X = kappa z^m: θ_X = θ_z/m; any other argument through D_X = D_z/X'(z))."""
        z = variable if variable is not None else self.z
        n = self.n
        th = api.symbol("hgtheta")
        Qs = expand(substitute(self.Q, {n: th - 1}))
        Ps = expand(substitute(self.P, {n: th}))
        X = self.argument
        mono = _monomial(X, z)
        if mono is not None:
            kappa, m = mono
            Qz = expand(substitute(Qs, {th: th / m}))
            Pz = expand(substitute(Ps, {th: th / m}))
            L = ThetaOperator.from_polynomial(Qz, th, z) - ThetaOperator.from_polynomial(Pz, th, z, left=X)
        else:
            # operator in X, then X = X(z): D_X = 1/(z X'(z)) θ_z
            Xs = api.symbol("hgX")
            LX = ThetaOperator.from_polynomial(Qs, th, Xs) - ThetaOperator.from_polynomial(Ps, th, Xs, left=Xs)
            ed = LX.to_d()
            dX = ThetaOperator([0, T(1 / (z * api.diff(X, z)))], z)
            L = ThetaOperator([], z)
            Dk = ThetaOperator([1], z)
            for k, e in enumerate(ed):
                if k:
                    Dk = dX * Dk
                L = L + ThetaOperator([T(substitute(e, {Xs: X}))], z) * Dk
        if not is_zero(substitute(self.Q, {n: -1})):
            L = ThetaOperator.theta(z) * L
        L = L.primitive() if mono is None else L
        if self.gauge is not None and z == self.z:
            # F = t0 G with t0 = const kappa^(-a) z^(-a m): t0 theta^k t0^(-1) = (theta + a m)^k
            shift = ThetaOperator([T(self.upper[0] * self._um), number(1)], z)
            out, P = ThetaOperator([], z), ThetaOperator([number(1)], z)
            for k, c in enumerate(L.coeffs):
                if k:
                    P = shift * P
                if c != 0:
                    out = out + ThetaOperator([c], z) * P
            L = out.primitive()
        return L

    def system(self) -> HolonomicSystem:
        """The HolonomicSystem: operator, singular points and local exponents (in the argument X),
        generic rank and exceptional divisors."""
        L = self.annihilator()
        n = self.n
        Xs = self.argument
        dP = poly_degree(self.P, n)
        q_needs_theta = not is_zero(substitute(self.Q, {n: -1}))
        dQ = poly_degree(self.Q, n) + (1 if q_needs_theta else 0)
        r = max(dP, dQ)
        th = api.symbol("hgtheta")
        Qth = expand(substitute(self.Q, {n: th - 1}) * (th if q_needs_theta else 1))
        # exponents at 0: roots of the indicial polynomial Qth
        lead, roots0, other0 = _split_linear(Qth, th)
        ex0 = [T(-a) for a in roots0] + [("roots", o) for o in other0]
        exponents, irregular, sing = {}, [], []
        zero = number(0)
        if dP <= dQ:
            exponents[zero] = ex0
        else:
            irregular.append(zero)
        sing.append(zero)
        if dP == dQ:
            Pc = poly_coeffs(expand(substitute(self.P, {n: th})), th)
            Qc = poly_coeffs(Qth, th)
            gamma_ = T(Qc.get(r - 1, number(0)) - Pc.get(r - 1, number(0)) + r - 1)
            one = number(1)
            exponents[one] = [number(k) for k in range(r - 1)] + [gamma_]
            sing.append(one)
        if dP >= dQ:
            lp, rootsP, otherP = _split_linear(self.P, n)
            exinf = [T(a) for a in rootsP] + [("roots", o) for o in otherP]
            if q_needs_theta:
                exinf.append(number(0))
            exponents[api.oo] = exinf
        else:
            irregular.append(api.oo)
        sing.append(api.oo)
        return HolonomicSystem(L, Xs, self.parameters, sing, exponents, r, self.divisors(), irregular)

    def divisors(self) -> list:
        """The exceptional parameter divisors (decided ones at numerical parameters are kept only when they
        hold): lower-parameter poles (ordinary family), terminating upper parameters, reducibility
        a_i - b_j ∈ ℤ (b_{q+1} = 1; Beukers-Heckman), logarithmic resonances at 0 (b_i - b_j ∈ ℤ), at
        infinity (a_i - a_j ∈ ℤ, p = q + 1) and at 1 (sum b - sum a ∈ ℤ, p = q + 1)."""
        if not self.is_pfq:
            return []
        out = []

        def add(expr, cond, kind, note):
            d = Divisor(T(expr), cond, kind, note)
            h = d.holds()
            if h is False:
                return
            out.append(d)

        a, b = self.upper, self.lower
        if not self.regularized:
            for bj in b:
                add(bj, "nonpositive_integer", "lower_pole", "the ordinary function has a pole in this "
                    "lower parameter (the regularized family is finite)")
        for ai in a:
            add(ai, "nonpositive_integer", "terminating", "the series terminates (a polynomial)")
        for ai in a:
            for bj in list(b) + [number(1)]:
                add(ai - bj, "integer", "reducible", "the monodromy is reducible; the operator factors")
        bb = list(b) + [number(1)]
        for i in range(len(bb)):
            for j in range(i + 1, len(bb)):
                add(bb[i] - bb[j], "integer", "log_resonance_0",
                    "local exponents at 0 differ by an integer: logarithmic solutions possible")
        if self.p == self.q + 1:
            for i in range(len(a)):
                for j in range(i + 1, len(a)):
                    add(a[i] - a[j], "integer", "log_resonance_inf",
                        "local exponents at infinity differ by an integer: logarithms at infinity")
            add(sum(b, number(0)) - sum(a, number(0)), "integer", "log_resonance_1",
                "the exponent at 1 is an integer: connection coefficients at 1 need a combined limit")
        return out

    # -- numerics (mpmath; non-certified comparator)
    def numeric(self, values=None, dps: int = 30, argument=None):
        """The value as an mpmath number at the given parameter values (and argument) with mpmath at dps
        digits (regularized families at lower poles through DLMF 16.2.5-type limits)."""
        import mpmath as mp
        F = self.substitute(values) if values else self
        if F.gauge is not None:
            zz = F._uz if argument is None else T(-1 / E(argument))
            if F.z in free(zz):
                raise ValueError("give a value for the variable (values={z: ...})")
            a, b = F.kummer_parameters()
            with mp.workdps(dps + 10):
                v = mp.hyperu(to_mp(a), to_mp(b), to_mp(zz)) * to_mp(F._uconst)
            return +v
        X = F.argument if argument is None else E(argument)
        if F.z in free(X) and argument is None:
            raise ValueError("give a value for the variable (values={z: ...})")
        with mp.workdps(dps + 10):
            if F.is_pfq:
                a = [to_mp(x) for x in F.upper]
                b = [to_mp(x) for x in F.lower]
                v = _mp_pfq(a, b, to_mp(X), F.regularized) * to_mp(F.t0)
            else:
                v = _mp_series(F, to_mp(X)) * to_mp(F.t0)
        return +v

    # -- certificates
    def _x_operator(self, L: ThetaOperator):
        """L (in z) as {(i, j): coefficient of X^j θ_X^i} with polynomial coefficients, or None."""
        mono = _monomial(self.argument, self.z)
        if mono is None or L.z != self.z:
            return None
        kappa, m = mono
        out = {}
        for i, c in enumerate(L.coeffs):
            num, den = fraction(c)
            if depends(den, self.z):
                return None
            for j, cj in poly_coeffs(num, self.z).items():
                if j % m:
                    return None
                coef = T(cj / den * m ** i / kappa ** (j // m))
                out[(i, j // m)] = out.get((i, j // m), number(0)) + coef
        return out

    def series_certificate(self, parts, statement: str = "", direct_terms: int = 12) -> SeriesCertificate:
        """Proof of sum_i op_i G_i = 0 where parts = [(op_i: ThetaOperator in z, G_i: Family whose
        coefficients are rho_i(N) times those of self, rho_i rational in N)] (see SeriesCertificate)."""
        N = api.symbol("hgN")
        n = self.n
        total = number(0)
        J = 0
        dens = []
        ops = []
        for op, G in parts:
            xo = self._x_operator(op.primitive() if False else op)
            if xo is None:
                raise UnsupportedDomainError("the certificate needs operators with polynomial coefficients in "
                                             "the argument X = kappa z^m")
            rho = self._coefficient_ratio(G, N)
            ops.append((xo, G))
            for (i, j), c in xo.items():
                J = max(J, j)
                Tj = number(1)
                for s in range(1, j + 1):
                    Tj = Tj * substitute(self.Q, {n: N - s}) / substitute(self.P, {n: N - s})
                term = c * (N - j) ** i * substitute(rho, {N: N - j}) * Tj
                dens.append(fraction(T(term))[1])
                total = total + term
        identity = T(total)
        bad = set()
        for d in dens:
            bad |= {r for r in _nonneg_integer_roots(d, N) if r >= J}
        complete = True
        note = ""
        K = None
        if bad:
            degs = [G.terminates() for _, G in parts] + [self.terminates()]
            if all(d is not None for d in degs):
                K = max(degs) + J + 1
            else:
                complete = False
                note = (f"special parameters: the identity in N does not cover N in {sorted(bad)}; "
                        "covered by continuity in the parameters")
        upto = max(J, (max(bad) + 1) if bad else 0, K or 0, min(direct_terms, J + 4))
        checked = self._direct_check(ops, upto)
        return SeriesCertificate(identity, J, checked, complete, note=note, statement=statement)

    def _direct_check(self, ops, upto: int) -> list:
        """[(N, ok)] for the coefficients of X^N, N < upto, computed from each family's own coefficients."""
        totals = [number(0)] * upto
        for xo, G in ops:
            cs = G.coefficients(upto)
            for (i, j), c in xo.items():
                for Nn in range(j, upto):
                    totals[Nn] = totals[Nn] + c * (Nn - j) ** i * cs[Nn - j]
        out = []
        for Nn, v in enumerate(totals):
            ok = is_zero(v)
            if not ok and "Gamma" in api.to_text(v):
                from .poles import _gnorm          # Γ(b + k) through one representative per class
                ok = _gnorm(v) == 0
            out.append((Nn, ok))
        return out

    def _coefficient_ratio(self, G: "Family", N) -> Expr:
        """rho(N) = c^G_N / c_N as a rational function of N (G a pFq with integer-shifted parameters, or the
        same declaration)."""
        if G is self or G == self:
            return number(1)
        if not (self.is_pfq and G.is_pfq and len(G.upper) == len(self.upper)
                and len(G.lower) == len(self.lower) and is_zero(G.argument - self.argument)):
            raise UnsupportedDomainError("the coefficient ratio needs pFq families with integer-shifted parameters")
        rho = T(G.t0 / self.t0) if self.t0 != 0 else None
        if rho is None or depends(rho, N):
            raise UnsupportedDomainError("prefactor ratio")
        for a, a2 in zip(self.upper, G.upper):
            m = integer_value(T(a2 - a))
            if m is None:
                raise UnsupportedDomainError("upper parameters differ by a non-integer")
            rho = rho * poch(a + N, m) / poch(a, m)              # (a + m)_N/(a)_N = (a + N)_m/(a)_m
        for b, b2 in zip(self.lower, G.lower):
            k = integer_value(T(b2 - b))
            if k is None:
                raise UnsupportedDomainError("lower parameters differ by a non-integer")
            if self.regularized != G.regularized:
                raise UnsupportedDomainError("mixed ordinary/regularized families")
            if self.regularized:
                rho = rho / poch(b + N, k)                         # Γ(b + N)/Γ(b + k + N)
            else:
                rho = rho * poch(b, k) / poch(b + N, k)            # (b)_N/(b + k)_N
        return T(rho)

    def check_annihilator(self, L: ThetaOperator | None = None) -> SeriesCertificate:
        """A SeriesCertificate that L F = 0 (default L = annihilator())."""
        L = self.annihilator() if L is None else L
        return self.series_certificate([(L, self)], statement=f"({L}) F = 0")


def _mp_pfq(a, b, X, regularized):
    import mpmath as mp
    if regularized:
        for j, bj in enumerate(b):
            if mp.isint(bj) and bj <= 0:
                m = int(-bj)
                pre = mp.mpf(1)
                for ai in a:
                    pre *= mp.rf(ai, m + 1)
                if pre == 0:
                    return mp.mpf(0)
                a2 = [ai + m + 1 for ai in a]
                b2 = [bi + m + 1 for i, bi in enumerate(b) if i != j] + [mp.mpf(m + 2)]
                return pre * X ** (m + 1) * _mp_pfq(a2, b2, X, True)
        g = mp.mpf(1)
        for bj in b:
            g *= mp.rgamma(bj)
        return g * _mp_pfq(a, b, X, False)
    # terminating with a lower nonpositive integer beyond the degree: sum directly
    for ai in a:
        if mp.isint(ai) and ai <= 0:
            K = int(-ai)
            s, t = mp.mpf(0), mp.mpf(1)
            for k in range(K + 1):
                s += t
                num = mp.mpf(1)
                for x in a:
                    num *= (x + k)
                den = mp.mpf(k + 1)
                for y in b:
                    den *= (y + k)
                if num == 0:
                    break
                if den == 0:
                    raise ParameterPole("lower-parameter pole")
                t = t * num / den * X
            return s
    for bj in b:
        if mp.isint(bj) and bj <= 0:
            raise ParameterPole("the ordinary function has a lower-parameter pole here",
                                hint="use the regularized family")
    if len(a) == 2 and len(b) == 1:
        return mp.hyp2f1(a[0], a[1], b[0], X)
    return mp.hyper(a, b, X)


def _mp_series(F, X):
    import mpmath as mp
    s, t, k = mp.mpf(0), mp.mpf(1), 0
    eps = mp.mpf(10) ** (-mp.mp.dps)
    while True:
        s += t
        p = to_mp(substitute(F.P, {F.n: k}))
        q = to_mp(substitute(F.Q, {F.n: k}))
        if p == 0:
            return s
        t = t * p / q * X
        k += 1
        if abs(t) < eps * abs(s) and k > 5:
            return s
        if k > 100000:
            raise UnsupportedDomainError("the series does not converge here")


# ---------------------------------------------------------------------------------------------- entry points


def hyper_family(upper, lower, z, regularized: bool = False, argument=None) -> Family:
    """The pFq family pFq(upper; lower; z) (the declaration behind the HG2 functions)."""
    return Family.pfq(upper, lower, z, argument=argument, regularized=regularized)


def as_family(F, z=None) -> Family:
    """A Family from a Family, a head expression (hypergeometric0F1/1F1/2F1/PFQ, plain or Regularized, and
    hypergeometricU as the gauged Kummer-U family; possibly times a factor free of the argument) or a tuple
    (upper, lower, z)."""
    if isinstance(F, Family):
        return F
    if isinstance(F, tuple) and len(F) in (3, 4):
        return Family.pfq(F[0], F[1], F[2], regularized=bool(F[3]) if len(F) == 4 else False)
    if isinstance(F, Expr):
        pre = number(1)
        core = F
        if F.kind == "mul":
            heads = [f for f in F.args if f.kind == "call" and (f.name in _HEADS or f.name == "hypergeometricU" or
                                                                f.name.startswith("hypergeometricPFQ"))]
            if len(heads) == 1:
                core = heads[0]
                pre = T(F / core)
        if core.kind == "call":
            name = core.name
            args = list(core.args)
            if name in _HEADS:
                p, q, reg = _HEADS[name]
                X = args[-1]
                var = z if z is not None else _variable_of(X)
                return Family.pfq(args[:p], args[p:p + q], var, argument=X, regularized=reg, t0=pre)
            if name == "hypergeometricU":
                return Family.kummer_u(args[0], args[1], args[2], const=pre)
            if name in ("hypergeometricPFQ", "hypergeometricPFQRegularized"):
                reg = name.endswith("Regularized")
                if args and args[0].kind == "list":
                    up, lo, X = list(args[0].args), list(args[1].args), args[2]
                else:
                    p, q = integer_value(args[0]), integer_value(args[1])
                    up, lo, X = args[2:2 + p], args[2 + p:2 + p + q], args[-1]
                var = z if z is not None else _variable_of(X)
                return Family.pfq(up, lo, var, argument=X, regularized=reg, t0=pre)
    raise UnsupportedDomainError(f"not a hypergeometric family: {F!r}",
                                 hint="pass hyper_family(upper, lower, z) or a hypergeometric head")


def _variable_of(X):
    fs = sorted(free(X), key=str)
    if len(fs) == 1:
        return fs[0]
    if T(X).kind == "symbol":
        return X
    return fs[0] if fs else api.symbol("z")


def annihilator(F, variable=None) -> ThetaOperator:
    """The θ-operator annihilating F (HGE §5.1), θ = z d/dz: θ prod (θ + b_j - 1) - z prod (θ + a_i) for
    pFq(a; b; z). F is a Family (hyper_family), a head or a user family (Family.from_ratio)."""
    return as_family(F).annihilator(variable)

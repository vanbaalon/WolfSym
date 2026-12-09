"""η-functions for weak-coupling QSC perturbation theory (ETA-1).

The eta functions (ETA-1 working convention C1, the same as the QSC prototype
package QSCWeakCoupling2.m):

    eta(u, s1, ..., sk) = sum_{n1 > n2 > ... > nk >= 0} prod_j (u + i n_j)^(-s_j),   eta(u) = 1,

so that eta(u, w) - eta(u + I, w) = u^(-sk) eta(u + I, w') and
eta(I, w) = I^(-|w|) zeta(w), with zeta(s1, ..., sk) the multiple zeta value.

>>> from wolfsymb import symbol, I, oo
>>> from wolfsymb.eta import EtaAlgebra, eta
>>> u = symbol("u")
>>> E = EtaAlgebra(u)
>>> E.canonical(eta(u, 2) * eta(u, 3))      # quasi-shuffle
>>> E.Sigma(eta(u + I, 2) / u**3)           # -eta(u, 2, 3): Sigma inverts F(u + I) - F(u)
>>> E.large_u(eta(u, 2), order=5)           # -I/u + 1/(2u^2) + ...
>>> E.small_u(eta(u, 2), order=1)           # u^-2 - zeta(2) - 2 I zeta(3) u

Elements are ordinary expressions; ``canonical`` reduces integer shifts to one
base point per class (Re c + i frac(Im c)), linearises products within a class
and puts every coefficient in canonical rational form.

Declared conventions (``CONVENTIONS``):
  * Σ inverts F(u + i) - F(u) (default "QSCWeakCoupling", as in the prototype) or
    F(u) - F(u + i) ("C1"); the zero-mode is fixed by requiring that the purely
    rational part of the result has no constant term at u = oo.
  * Words starting with 1 diverge. They are formal symbols obeying the shift
    relation, the derivative and the quasi-shuffle product (the regularisation
    that drops log N, so eta(u, 1) = I psi(-I u)). They are evaluated, and expanded at
    large u (with log u), as polynomials in eta(u, 1); values at u = I are not provided.
"""

from __future__ import annotations

import random

from . import _core
from .api import I, eta, evaluate, oo, rational, series, substitute, zeta
from ._core import Expr

__all__ = ["EtaAlgebra", "EtaSeries", "eta", "zeta", "stuffle", "eval_words", "zeta_stats",
           "zeta_stats_reset", "zeta_max_weight", "set_zeta_max_weight", "set_zeta_table_builds",
           "zeta_tables_cached", "zeta_reduce_check"]


# ---------------------------------------------------------------- MZV-layer controls (C++: cpp/mzv/reduce.hpp)

def zeta_max_weight() -> int:
    """The runtime cap on the MZV weight (20 by default, $WOLFSYMB_MAX_ZETA_WEIGHT): the only source of the cap."""
    return _core.zeta_max_weight()


def set_zeta_max_weight(w: int) -> None:
    """Raise or lower the MZV weight cap (at most 30). Weights above those cached need their tables built once."""
    _core.set_zeta_max_weight(int(w))


def set_zeta_table_builds(allowed: bool) -> None:
    """Allow or forbid building MZV reduction tables; forbidden, a missing table raises E_ETA_TABLES at once."""
    _core.set_zeta_table_builds(bool(allowed))


def zeta_tables_cached(weight: int) -> bool:
    """Whether every reduction table up to `weight` is loaded or on disk (no build needed)."""
    return _core.zeta_tables_cached(int(weight))


def zeta_stats() -> dict:
    """Counters of the MZV/eta layer: words reduced, table loads and builds (seconds per weight), refusals by
    code (refused_E_ETA_WEIGHT, refused_E_ETA_TABLES), eta series and Laurent requests, self-checks,
    the cap and the build policy."""
    return dict(_core.zeta_stats())


def zeta_stats_reset() -> None:
    _core.zeta_stats_reset()


def zeta_reduce_check(words, digits: int = 30) -> float:
    """The largest |zeta(w) - zeta_reduce(zeta(w))| over the words, both evaluated with Arb (an exactness check)."""
    return _core.zeta_reduce_check([[int(a) for a in w] for w in words], int(digits))


class EtaSeries:
    """An exact truncated Laurent series sum_k c_k u^k + O(u^end) at u = 0 with coefficients that are
    polynomials in MZVs (cpp/eta/packet.hpp). Arithmetic stays in C++; ``coefficients()`` converts.
    A max_weight >= 0 drops every term of MZV weight above it (zeta(w): |w|, pi and EulerGamma: 1)."""

    __slots__ = ("_p", "max_weight")

    def __init__(self, packet, max_weight: int = -1):
        self._p = packet
        self.max_weight = max_weight

    @property
    def valuation(self) -> int:
        return self._p.valuation

    @property
    def end(self) -> int:
        """The series is exact modulo u^end."""
        return self._p.end

    def coefficients(self) -> list:
        """[c_valuation, ..., c_(end-1)]."""
        return self._p.coefficients()

    def coefficient(self, k: int):
        return self._p.coefficient(k)

    def max_term_weight(self) -> int:
        return self._p.max_weight()

    def terms(self) -> int:
        return self._p.terms()

    def _wrap(self, p):
        return EtaSeries(p, self.max_weight)

    def __add__(self, o):
        return self._wrap(self._p.add(o._p, 1))

    def __sub__(self, o):
        return self._wrap(self._p.add(o._p, -1))

    def __mul__(self, o):
        if isinstance(o, EtaSeries):
            return self._wrap(self._p.mul(o._p, self.max_weight))
        return self._wrap(self._p.scale(o if isinstance(o, Expr) else _core.number(o, None), self.max_weight))

    __rmul__ = __mul__

    def __truediv__(self, o):
        return self * o.inv()

    def __pow__(self, n: int):
        return self._wrap(self._p.pow(int(n), self.max_weight))

    def inv(self):
        return self._wrap(self._p.inv(self.max_weight))

    def log(self):
        return self._wrap(self._p.log(self.max_weight))

    def exp(self):
        return self._wrap(self._p.exp(self.max_weight))

    def truncate(self, end: int):
        return self._wrap(self._p.truncate(int(end)))

    def times_power(self, k: int):
        """The series times u^k."""
        return self._wrap(self._p.shift_valuation(int(k)))

    def weight_filter(self, max_weight: int):
        return EtaSeries(self._p.weight_filter(int(max_weight)), self.max_weight)

    def reduce(self):
        """Every MZV in the Data Mine basis (for series built with reduce=False)."""
        return self._wrap(self._p.reduce())

    def check(self, word, shift: int, digits: int = 30) -> float:
        """For the series of eta(u + I shift, word): the largest relative deviation of its coefficients from
        the Cauchy integral of eta (Arb); exact series give about 10^-digits."""
        return _core.eta_series_check(self._p, [int(a) for a in word], int(shift), int(digits))

    def __repr__(self):
        return f"EtaSeries(valuation={self.valuation}, end={self.end}, terms={self.terms()})"


# Conventions by name. "QSCWeakCoupling" (the default) is that of the weak-coupling
# QSC package QSCWeakCoupling2.m used for Konishi and the quark-antiquark potential
# (Gromov et al.): the same eta functions as ETA-1's working convention C1, with
# Sigma inverting F(u + I) - F(u). "C1" inverts F(u) - F(u + I) instead.
_COMMON = {
    "definition": "eta(u, s1..sk) = sum_{n1>...>nk>=0} prod (u + I n_j)^(-s_j)",
    "index_order": "s1 outermost (largest summation index)",
    "step": "I",
    "regularisation": "words starting with 1 are formal (log N dropped: eta(u, 1) = I psi(-I u))",
    "zeta": "zeta(s1..sk) = sum_{n1>...>nk>=1} prod n_j^(-s_j)",
}
CONVENTIONS = {
    "QSCWeakCoupling": dict(_COMMON, sigma="Sigma[F](u + I) - Sigma[F](u) = F(u); Sigma[u^-s] = -eta(u, s); "
                                           "rational part without constant term at u = oo"),
    "C1": dict(_COMMON, sigma="Sigma[F](u) - Sigma[F](u + I) = F(u); Sigma[u^-s] = eta(u, s); "
                              "rational part without constant term at u = oo"),
}


def stuffle(a, b) -> dict:
    """Quasi-shuffle product of two words: {word: multiplicity}."""
    return {tuple(w): n for w, n in _core.eta_stuffle(list(a), list(b))}


def eval_words(words, points, digits: int = 30):
    """Batch C++ Arb evaluation of multiple eta words [w_1, ...] at complex points [u_1, ...].
    Returns a 2D list [[(real_str, imag_str, radius), ...] per word]."""
    ctx = _core.default_context()
    pts = [p if isinstance(p, Expr) else _core.number(p, ctx) for p in points]
    wlist = [[int(x) for x in w] for w in words]
    return _core.eta_eval_batch(wlist, pts, int(digits))


class EtaAlgebra:
    """Canonical forms, shifts, products, derivatives, Σ and expansions of
    expressions built from rational functions of ``u`` and eta(u + c, s...)."""

    def __init__(self, u: Expr, step=None, convention: str = "QSCWeakCoupling"):
        if step is not None and step != I:
            raise NotImplementedError("only the step I is implemented")
        if convention not in CONVENTIONS:
            raise NotImplementedError(f"unknown convention {convention!r}; see wolfsymb.eta.CONVENTIONS")
        self.u = u
        self.convention = convention
        self.conventions = dict(CONVENTIONS[convention])
        self._core = _core.EtaAlgebra(u)
        self._ring = None

    # ---------------------------------------------------------------- packets (exact Laurent series at u = 0)

    def ring(self, even_basis: str = "pi"):
        """The coefficient ring of this algebra's packets (atoms and caches are shared between its series)."""
        if self._ring is None or self._ring[0] != even_basis:
            self._ring = (even_basis, _core.ZetaRing(self.u.context, even_basis))
        return self._ring[1]

    def taylor(self, word, shift: int, order: int, reduce: bool = True, max_weight: int | None = None):
        """eta(u + I shift, word) at u = 0 through u^order (poles included for shift <= 0) as an EtaSeries,
        straight from the shift relation and the lattice values (no generic series expansion)."""
        mw = -1 if max_weight is None else int(max_weight)
        return EtaSeries(self.ring().eta([int(a) for a in word], int(shift), int(order), mw, bool(reduce)), mw)

    def laurent(self, f, order: int, reduce: bool = True, max_weight: int | None = None):
        """The Laurent series of f at u = 0 through u^order. f is built from rational functions of u,
        eta(u + I m, ...), exp, log and integer powers; each eta factor is expanded only as deep as the
        poles of its co-factors require (see depth_plan), and every product is truncated."""
        mw = -1 if max_weight is None else int(max_weight)
        return EtaSeries(self.ring().laurent(self._e(f), self.u, int(order), mw, bool(reduce)), mw)

    def from_coefficients(self, valuation: int, coefficients):
        """An EtaSeries sum_k coefficients[k] u^(valuation + k) + O(u^(valuation + len))."""
        return EtaSeries(self.ring().from_coefficients(int(valuation), [self._e(c) for c in coefficients]))

    def zhukovsky(self, series, kmax: int, max_weight: int | None = None) -> list:
        """[h^k] sum_r h^r f_r(w + h/w), k = 0..kmax, from the series f_r (EtaSeries of this algebra)."""
        mw = -1 if max_weight is None else int(max_weight)
        return [EtaSeries(p, mw) for p in self.ring().zhukovsky([f._p for f in series], int(kmax), mw)]

    def depth_plan(self, f, order: int, max_weight: int | None = None) -> dict:
        """How deep each eta(u + I m, w) in f must be expanded for the coefficient of u^order of f:
        {"entries": [{"word", "shift", "order", "valuation", "weight", "weight_capped"}, ...],
         "exact": bool, "max_weight_needed": int}. "exact" is False when a negative power of a sum
        containing eta was planned with an estimated valuation (laurent() still computes it exactly)."""
        mw = -1 if max_weight is None else int(max_weight)
        rows, exact, need = _core.eta_depth_plan(self._e(f), self.u, int(order), mw)
        keys = ("word", "shift", "order", "valuation", "weight", "weight_capped")
        return {"entries": [dict(zip(keys, (tuple(r[0]),) + tuple(r[1:]))) for r in rows], "exact": exact,
                "max_weight_needed": need}

    def element(self, f):
        """The native element of f (EtaElement): products, sums, shifts, derivatives and Sigma
        on it stay in the native representation; ``to_expr()`` converts back on request."""
        if isinstance(f, _core.EtaElement):
            return f
        return _core.eta_element(self._core, self._e(f))

    def eta(self, *s):
        """eta(*s)(arg): the eta function with indices s at arg."""
        return lambda arg: eta(arg, *s)

    def _e(self, f) -> Expr:
        return f if isinstance(f, Expr) else _core.number(f, self.u.context)

    def canonical(self, f) -> Expr:
        if isinstance(f, _core.EtaElement):
            return f
        return self._core.canonical(self._e(f))

    def shift(self, f, delta) -> Expr:
        """F(u + delta) in canonical form (delta a Gaussian rational)."""
        if isinstance(f, _core.EtaElement):
            return f.shift(self._e(delta))
        return self._core.shift(self._e(f), self._e(delta))

    def product(self, f, g) -> Expr:
        if isinstance(f, _core.EtaElement):
            return f * g
        return self._core.product(self._e(f), self._e(g))

    def diff(self, f) -> Expr:
        if isinstance(f, _core.EtaElement):
            return f.diff()
        return self._core.diff(self._e(f))

    def Sigma(self, f) -> Expr:
        """Σ[F] under the algebra's convention: Σ[F](u + I) - Σ[F](u) = F(u) for
        "QSCWeakCoupling", Σ[F](u) - Σ[F](u + I) = F(u) for "C1"; the purely
        rational part of the result has no constant term at u = oo."""
        if isinstance(f, _core.EtaElement):
            s = f.sigma()
        else:
            s = self._core.sigma(self._e(f))
        return s if self.convention == "C1" else -s

    sigma = Sigma

    def analytic_split(self, f, line_im=0):
        """Split f(u) = f_+(u) + f_-(u) relative to Im(u) = line_im:
        f_+ is analytic in Im(u) > line_im, f_- is rational and analytic in Im(u) < line_im (decaying at oo)."""
        lim = self._e(line_im)
        if isinstance(f, _core.EtaElement):
            return f.analytic_split(lim)
        return self._core.analytic_split(self._e(f), lim)

    def half_shift_R(self, f, line_im=0):
        """Continuum NA shift-ladder operator (R f)(u) = f_+(u + I/2) + f_-(u - I/2) relative to Im(u) = line_im."""
        lim = self._e(line_im)
        if isinstance(f, _core.EtaElement):
            return f.half_shift_R(lim)
        return self._core.half_shift_R(self._e(f), lim)

    def eval_words(self, words, points, digits: int = 30):
        """Batch C++ Arb evaluation of multiple eta words at complex points."""
        pts = [self._e(p) for p in points]
        wlist = [[int(x) for x in w] for w in words]
        return _core.eta_eval_batch(wlist, pts, int(digits))

    def terms(self, f):
        """[(coefficient, [(shift, word), ...]), ...] of the canonical form."""
        return [(c, [(s, tuple(w)) for s, w in fs]) for c, fs in self._core.terms(self._e(f))]

    def summary(self, f) -> dict:
        t = self.terms(f)
        words = {w for _, fs in t for _, w in fs}
        return {
            "terms": len(t),
            "words": len(words),
            "max_weight": max((sum(w) for w in words), default=0),
            "max_depth": max((len(w) for w in words), default=0),
            "shift_classes": sorted({str(s) for _, fs in t for s, _ in fs}),
        }

    def large_u(self, f, order=10):
        """Asymptotic series at u -> oo through u^-order (Euler–Maclaurin, cached per word)."""
        return series(self._e(f), self.u, oo, order)

    def small_u(self, f, order=4, at=0, reduce: bool = True, even_basis: str = "pi"):
        """Laurent series at u = at. At a lattice point i m the coefficients are multiple
        zeta values (alternating sums for twisted words); with reduce=True (default) they
        are written in the Data Mine basis by zeta_reduce."""
        s = series(self._e(f), self.u, at, order)
        if not reduce:
            return s
        from .api import zeta_reduce
        return zeta_reduce(s, even_basis)

    def check_numeric(self, lhs, rhs=0, points: int = 3, digits: int = 30, seed: int = 1) -> float:
        """Largest |lhs - rhs| at random complex points (relative to the size of lhs)."""
        rng = random.Random(seed)
        worst = 0.0
        d = self._e(lhs) - self._e(rhs)
        for _ in range(points):
            x = rational(rng.randint(-20, 20), 7) + rational(rng.randint(1, 30), 11) * I
            a = evaluate(substitute(d, {self.u: x}), backend="arb", digits=digits)
            b = evaluate(substitute(self._e(lhs), {self.u: x}), backend="arb", digits=digits)
            mag = lambda z: (float(z.real) ** 2 + float(z.imag) ** 2) ** 0.5
            worst = max(worst, mag(a) / max(1.0, mag(b)))
        return worst

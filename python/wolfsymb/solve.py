"""Solutions of zero-dimensional polynomial systems (catalogue: solve).

``solve(equations, unknowns)`` computes the grevlex Groebner basis with F4, then a rational
univariate representation (RUR): a linear form t of the unknowns, a squarefree polynomial
m with m(t) = 0, and x_i = g_i(t) / m'(t) (cpp/groebner/rur.cpp). From it:

* ``exact()``: each irreducible factor f of m over Q contributes deg f solutions. Factors of
  degree 1 give rational solutions, degree 2 explicit square roots; higher degrees give
  :class:`AlgebraicNumber` values (a polynomial in a numbered root of f).
* ``numeric(digits)``: certified complex balls (FLINT ``arb_fmpz_poly_complex_roots``).
* ``real(digits)``: the real solutions (exactly those with a real t-value).
"""

from __future__ import annotations

from . import _core
from ._core import Expr
from .api import Ball, _accepts_budget, _as_expr, number, parse, symbol, sqrt
from .errors import UnsupportedDomainError


def _ball(t):
    re, im, re_d, im_d, rad, certified = t
    return Ball(re, im, rad, re_d, im_d, certified)


def _poly(coeffs, var):
    out = number(0)
    for k, c in enumerate(coeffs):
        out = out + c * var**k
    return out


class AlgebraicNumber:
    """The value h(theta), where theta is root number ``index`` (0-based, FLINT/Mathematica
    order: real roots increasing, then complex roots by real part, conjugates together with
    the negative imaginary part first) of the irreducible polynomial f over Q."""

    __slots__ = ("f", "index", "h")

    def __init__(self, f, index: int, h):
        self.f = tuple(f)
        self.index = index
        self.h = tuple(h)

    def n(self, digits: int = 30) -> Ball:
        """A certified ball for the value."""
        rows = _core.evaluate_at_roots(list(self.f), [list(self.h)], [number(1)], digits)
        return _ball(rows[self.index][1])

    def minimal_polynomial(self, x: Expr) -> Expr:
        """The minimal polynomial of the value over Q, in the variable x."""
        from .algebra import quotient_ring
        th = symbol("thetaroot")
        R = quotient_ring([th], [_poly(self.f, th)])
        return R.minimal_polynomial(_poly(self.h, th), x)

    def to_mathematica(self) -> str:
        from .api import to_mathematica
        x = symbol("x")
        root = f"Root[Function[x, {to_mathematica(_poly(self.f, x))}], {self.index + 1}]"
        return to_mathematica(_poly(self.h, x)).replace("x", f"({root})") if len(self.h) > 1 or self.h != (1,) else root

    def __repr__(self):
        th = symbol("theta")
        return f"AlgebraicNumber({_poly(self.h, th)}, theta = root {self.index} of {_poly(self.f, th)})"

    def __complex__(self):
        return complex(self.n(20))


class Solutions:
    """The solutions of a zero-dimensional system: ``len`` is the number of distinct
    solutions, ``dimension`` counts them with multiplicity (the dimension of Q[x]/I)."""

    def __init__(self, unknowns, rur):
        self.unknowns = tuple(unknowns)
        self._rur = rur
        self._exact = None

    @property
    def dimension(self) -> int:
        return int(self._rur["dimension"])

    def __len__(self):
        return max(len(self._rur["m"]) - 1, 0)

    @property
    def rur(self) -> dict:
        """{"T", "t", "m", "mu", "g"}: t = linear form of the unknowns, m(T) squarefree with
        m(t) = 0, unknown = g[unknown](T) / m'(T); mu(T) is the minimal polynomial of t
        (multiplicities)."""
        T = symbol("T")
        r = self._rur
        t = number(0)
        for w, x in zip(r["weights"], self.unknowns):
            t = t + w * x
        return {"T": T, "t": t, "m": _poly(r["m"], T), "mu": _poly(r["mu"], T),
                "g": {x: _poly(g, T) for x, g in zip(self.unknowns, r["g"])}}

    def exact(self) -> list[dict]:
        """Exact solutions: rationals, square roots (quadratic factors) or AlgebraicNumber."""
        if self._exact is None:
            out = []
            if len(self):
                split = _core.rur_split(self._rur["m"], self._rur["mu"], self._rur["g"]) if self._real() else self._gaussian_split()
                for f, mult, hs in split:
                    for k, sol in enumerate(_factor_solutions(f, hs)):
                        out.append(_Solution({x: v for x, v in zip(self.unknowns, sol)}, mult))
            self._exact = out
        return list(self._exact)

    def _real(self) -> bool:
        r = self._rur
        return all(c.is_number() and str(c).find("I") < 0 for c in list(r["m"]) + list(r["mu"]) + [c for g in r["g"] for c in g])

    def _gaussian_split(self):
        """(f, multiplicity, h) per irreducible factor f of m over Q(i): h = g / m' mod f."""
        from .algebra import quotient_ring
        from .api import coefficients, expand, factor, together
        T = symbol("T")
        r = self._rur
        m, mu = _poly(r["m"], T), _poly(r["mu"], T)
        dm = expand(_core.diff(m, T, 1))
        fac = factor(m, gaussian=True)
        parts = list(fac.args) if fac.kind == "mul" else [fac]
        out = []
        for part in parts:
            base = part.args[0] if part.kind == "pow" else part
            if T not in _core.free_symbols(base):
                continue
            cs = coefficients(expand(base), T)
            deg = max(cs)
            lead = cs[deg]
            f = [together(cs.get(d, number(0)) / lead) for d in range(deg + 1)]
            fexpr = _poly(f, T)
            mult, rest = 0, mu
            while True:  # multiplicity of f in mu
                q = together(rest / fexpr)
                if T in _core.free_symbols(_core.denominator(q)):
                    break
                mult, rest = mult + 1, q
            R = quotient_ring([T], [fexpr])
            inv = R.inverse(dm)
            hs = []
            for g in r["g"]:
                h = R.reduce(_poly(g, T) * inv)
                hc = coefficients(expand(h), T) if h != 0 else {}
                hs.append([hc.get(d, number(0)) for d in range(max(hc) + 1)] if hc else [])
            out.append((f, max(mult, 1), hs))
        return out

    def multiplicities(self) -> list[int]:
        """Multiplicities, in the order of exact()."""
        return [s.multiplicity for s in self.exact()]

    def numeric(self, digits: int = 30) -> list[dict]:
        """Certified complex balls for every solution, ordered by the t-values as roots of m."""
        r = self._rur
        if not len(self):
            return []
        dm = [k * c for k, c in enumerate(r["m"])][1:]
        rows = _core.evaluate_at_roots(r["m"], [list(g) for g in r["g"]], dm, digits)
        return [{x: _ball(v) for x, v in zip(self.unknowns, row[1:])} for row in rows]

    def real(self, digits: int = 30) -> list[dict]:
        """The real solutions, increasing in t (certified: a real t-value gives real coordinates;
        only the real roots of m are isolated, by Descartes' rule with bisection)."""
        r = self._rur
        if not len(self):
            return []
        dm = [k * c for k, c in enumerate(r["m"])][1:]
        rows = _core.evaluate_at_roots(r["m"], [list(g) for g in r["g"]], dm, digits, True)
        return [{x: _ball(v) for x, v in zip(self.unknowns, row[1:])} for row in rows]

    def __iter__(self):
        return iter(self.exact())

    def __getitem__(self, k):
        return self.exact()[k]

    def __repr__(self):
        return f"Solutions({len(self)} distinct, dimension {self.dimension})"


class _Solution(dict):
    """A solution: a dict unknown -> value, with its multiplicity."""

    def __init__(self, values, multiplicity: int = 1):
        super().__init__(values)
        self.multiplicity = multiplicity


def _factor_solutions(f, hs):
    """Coordinates for the deg f roots of the irreducible factor f."""
    d = len(f) - 1
    if d == 1:
        r = -f[0] / f[1]
        return [[_poly(h, r) if h else number(0) for h in hs]]
    if d == 2:
        c, b, a = f
        disc = b * b - 4 * a * c
        out = []
        # by real part, then imaginary part (conjugate pairs: the negative imaginary part first)
        roots = sorted([(-b - sqrt(disc)) / (2 * a), (-b + sqrt(disc)) / (2 * a)],
                       key=lambda e: (round(_core_eval(e).real, 12), _core_eval(e).imag))
        for th in roots:
            out.append([_expand(_poly(h, th)) if h else number(0) for h in hs])
        return out
    return [[AlgebraicNumber(f, k, h if h else [number(0)]) for h in hs] for k in range(d)]


def _core_eval(e):
    from .api import evaluate
    return complex(evaluate(e, backend="arb", digits=20))


def _expand(e):
    from .api import expand
    return expand(e)


@_accepts_budget
def solve(equations, unknowns) -> Solutions:
    """Solutions of a polynomial system with rational coefficients (equations are
    expressions equal to zero, or (lhs, rhs) pairs). Zero-dimensional systems only:
    positive-dimensional systems raise UnsupportedDomainError (see groebner_basis).

    >>> x, y = symbols("x y")
    >>> S = solve([x**2 + y**2 - 5, x*y - 2], [x, y])
    >>> len(S), S.real(5)[0]
    """
    xs = [_as_expr(u) if not isinstance(u, str) else symbol(u) for u in unknowns]
    names = {str(s): s for s in xs}
    polys = []
    for e in equations:
        if isinstance(e, tuple):
            lhs, rhs = e
            e = _as_expr(lhs) - _as_expr(rhs)
        elif isinstance(e, str):
            if "==" in e:
                lhs, rhs = e.split("==")
                e = parse(lhs, symbols=names) - parse(rhs, symbols=names)
            else:
                e = parse(e, symbols=names)
        polys.append(_as_expr(e))
    try:
        rur = _core.rur(polys, xs)
    except UnsupportedDomainError as e:
        if "positive-dimensional" not in str(e):
            raise
        from .algebra import ideal_dimension
        d, ind = ideal_dimension(polys, xs)
        raise UnsupportedDomainError(
            f"solve: the solution set has dimension {d} (independent unknowns {', '.join(map(str, ind))}); "
            "solve handles finitely many solutions only (see groebner_basis and ideal_dimension)") from None
    return Solutions(xs, rur)

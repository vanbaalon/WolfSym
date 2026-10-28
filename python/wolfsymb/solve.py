"""Solutions of zero-dimensional polynomial systems (catalogue: solve).

``solve(equations, unknowns)`` computes the grevlex Groebner basis with F4, then a rational
univariate representation (RUR): a linear form t of the unknowns, a squarefree polynomial
m with m(t) = 0, and x_i = g_i(t) / m'(t) (cpp/groebner/rur.cpp). From it:

* ``exact()``: each irreducible factor f of m over Q contributes deg f solutions. Factors of
  degree 1 give rational solutions, degree 2 explicit square roots; higher degrees give
  :class:`AlgebraicNumber` values (a polynomial in a numbered root of f).
* ``numeric(digits)``: certified complex balls (FLINT ``arb_fmpz_poly_complex_roots``).
* ``real(digits)``: the real solutions (exactly those with a real t-value).

Systems with parameters (symbols that are not unknowns) or with infinitely many solutions
give :class:`ParametricSolutions`: the independent unknowns of a positive-dimensional system
become parameters, and the generic solutions over Q(parameters) come from a lex Groebner
basis with a separating linear form T (shape position): x_i = -r_i(T) / c_i, with T a root
of an irreducible factor of m(T) over Q[parameters]. A square system is first tried with T = x_1 directly
(zero-dimensional over Q(parameters) when that basis is in shape position, so no dimension computation at a
random point); small parametric bases come from a budgeted Buchberger run over Q(parameters) in the kernel
(cpp/algebra/quotient.cpp), tens of microseconds instead of the ~1 ms of evaluation and interpolation.
"""

from __future__ import annotations

import random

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


class AlgebraicFunction:
    """The value h(theta), where theta is a root of the irreducible polynomial f over
    Q(parameters): one of the deg f conjugate solutions of a parametric system. ``at``
    specialises the parameters."""

    __slots__ = ("f", "h", "index")

    def __init__(self, f, h, index: int):
        self.f = tuple(f)
        self.h = tuple(h)
        self.index = index

    def at(self, values) -> list:
        """The deg f values at the given parameter values ({symbol: number}), as exact
        expressions or AlgebraicNumber (theta numbered as in AlgebraicNumber)."""
        from .api import substitute, together
        f = [together(substitute(c, values)) for c in self.f]
        h = [together(substitute(c, values)) for c in self.h]
        if f[-1] == 0:
            raise UnsupportedDomainError("AlgebraicFunction.at: the leading coefficient vanishes at these values")
        T = symbol("T")
        S = solve([_poly(f, T)], [T])
        return [_expand(_poly(h, s[T])) if not isinstance(s[T], AlgebraicNumber) else
                AlgebraicNumber(s[T].f, s[T].index, _compose(h, s[T].h, s[T].f)) for s in S.exact()]

    def __repr__(self):
        th = symbol("theta")
        return f"AlgebraicFunction({_poly(self.h, th)}, theta = root {self.index} of {_poly(self.f, th)})"


def _compose(h, g, f):
    """Coefficients of h(g(theta)) mod f(theta), over Q."""
    from .algebra import quotient_ring
    from .api import coefficients, expand
    th = symbol("thetaroot")
    R = quotient_ring([th], [_poly(f, th)])
    r = R.reduce(_poly(h, _poly(g, th)))
    cs = coefficients(expand(r), th) if r != 0 else {0: number(0)}
    return [cs.get(d, number(0)) for d in range(max(cs) + 1)]


class ParametricSolutions:
    """Generic solutions of a polynomial system over Q(parameters).

    ``parameters``: the symbols the solutions depend on (the given ones, then the
    independent unknowns ``free`` of a positive-dimensional system). ``exact()`` lists
    dicts unknown -> value (free unknowns map to themselves): rational functions, square
    roots, or :class:`AlgebraicFunction` values.

    The solutions are generic. ``conditions`` lists irreducible polynomials in the
    parameters such that, wherever none of them vanishes, the specialised system has exactly
    these solutions, distinct (the lex basis specialises, Kalkbrener, and no two solutions
    merge: leading coefficients of the basis and of the factors of m(T), their
    discriminants and pairwise resultants). ``cases()`` solves the system on each of these
    hypersurfaces; ``at(values)`` solves it exactly at a point; ``multiplicities()`` gives
    the generic multiplicity of each solution.
    """

    def __init__(self, equations, unknowns, parameters, free, components, conditions, dimension, given=(), form=None):
        self.equations = list(equations)
        self.unknowns = tuple(unknowns)
        self.parameters = tuple(parameters)
        self.free = tuple(free)
        self.components = components  # [(f coefficients in T, {x: (h coefficients, c)})]
        self.conditions = conditions
        self.dimension = dimension
        self._given = tuple(given)  # the parameters that are not unknowns
        self._form = form or {}     # T = sum form[x] * x
        self._exact = None
        self._mult = None

    def __len__(self):
        """The number of generic solutions (over the algebraic closure of Q(parameters))."""
        return sum(len(f) - 1 for f, _ in self.components)

    def exact(self) -> list[dict]:
        if self._exact is None:
            from .api import together
            T = symbol("T")
            out = []
            for f, xs in self.components:
                d = len(f) - 1
                if d <= 2:
                    if d == 1:
                        roots = [together(-f[0] / f[1])]
                    else:
                        c, b, a = f
                        r = _sqrt(together(b * b - 4 * a * c))
                        roots = [together((-b - r) / (2 * a)), together((-b + r) / (2 * a))]
                    for th in roots:
                        sol = {u: u for u in self.free}
                        for x, (h, c) in xs.items():
                            v = _poly(h, th) / c
                            sol[x] = together(v) if d == 1 else _simplify_root(v)
                        out.append(_Solution({x: sol[x] for x in self.unknowns}))
                else:
                    for k in range(d):
                        sol = {u: u for u in self.free}
                        for x, (h, c) in xs.items():
                            sol[x] = AlgebraicFunction(f, [together(hc / c) for hc in h], k)
                        out.append(_Solution({x: sol[x] for x in self.unknowns}))
            self._exact = out
        return list(self._exact)

    def multiplicities(self) -> list[int]:
        """The multiplicity of every solution, in the order of exact(): found at a random
        point of the parameters (exact solving there), matched to the components by T."""
        if self._mult is None:
            from .api import evaluate, substitute
            rng = random.Random(97)
            rest = [x for x in self.unknowns if x not in self.free]
            per_comp = None
            for _ in range(4):
                pt = {q: number(rng.randint(10**4, 10**5)) for q in self.parameters}
                S0 = solve([substitute(e, pt) for e in self.equations], rest)
                sols = S0.exact()
                if len(sols) != len(self):
                    continue
                fs = [[complex(evaluate(substitute(c, pt), backend="arb", digits=40)) for c in f] for f, _ in self.components]
                per_comp = [0] * len(self.components)
                for sol in sols:
                    t = sum(complex(evaluate(w, backend="arb", digits=20)) * complex(evaluate(sol[x], backend="arb", digits=40) if not isinstance(sol[x], AlgebraicNumber)
                                                 else sol[x].n(40)) for x, w in self._form.items())
                    def size(f):
                        v = sum(c * t ** k for k, c in enumerate(f))
                        scale = sum(abs(c) * abs(t) ** k for k, c in enumerate(f)) or 1.0
                        return abs(v) / scale
                    j = min(range(len(fs)), key=lambda j: size(fs[j]))
                    per_comp[j] = max(per_comp[j], sol.multiplicity)
                break
            if per_comp is None:
                raise UnsupportedDomainError("multiplicities: no generic point found")
            self._mult = [per_comp[j] for j, (f, _) in enumerate(self.components) for _k in range(len(f) - 1)]
        return list(self._mult)

    def cases(self) -> list[tuple]:
        """[(g, solutions)]: for every condition g, the solutions of the system together with
        g = 0. A parameter of g of lowest degree becomes an unknown (a free unknown is one
        already); the result is again Solutions or ParametricSolutions, with its own cases()."""
        from .api import degree, free_symbols
        out = []
        for g in self.conditions:
            syms = [q for q in self.parameters if q in set(free_symbols(g))]
            if not syms:
                continue
            q = min(reversed(syms), key=lambda v: degree(g, v))
            unknowns = list(self.unknowns) + ([q] if q in self._given else [])
            out.append((g, solve(list(self.equations) + [g], unknowns)))
        return out

    def at(self, values) -> Solutions:
        """The exact solutions after substituting {parameter: number} (all parameters,
        including the free unknowns)."""
        from .api import substitute
        vals = {(_as_expr(k) if not isinstance(k, str) else symbol(k)): _as_expr(v) for k, v in values.items()}
        missing = [str(p) for p in self.parameters if p not in vals]
        if missing:
            raise ValueError(f"ParametricSolutions.at: no values for {', '.join(missing)}")
        rest = [x for x in self.unknowns if x not in self.free]
        return solve([substitute(e, vals) for e in self.equations], rest)

    def __iter__(self):
        return iter(self.exact())

    def __getitem__(self, k):
        return self.exact()[k]

    def __repr__(self):
        extra = f", free {', '.join(map(str, self.free))}" if self.free else ""
        return (f"ParametricSolutions({len(self)} generic, parameters {', '.join(map(str, self.parameters))}"
                f"{extra})")


def _sqrt(disc):
    """sqrt(disc) with square factors of the numerator and the denominator taken out."""
    from .api import factor
    from fractions import Fraction
    num, den = _core.numerator(disc), _core.denominator(disc)
    outside, inside = number(1), number(1)
    for part, sign in ((factor(num), 1), (factor(den), -1)):
        for f in (list(part.args) if part.kind == "mul" else [part]):
            base, k = (f.args[0], int(str(f.args[1]))) if f.kind == "pow" and f.args[1].is_number() else (f, 1)
            if base.is_number():
                q = Fraction(str(base)) ** k
                for v, setter in ((q.numerator, 1), (q.denominator, -1)):
                    sq = _square_part(abs(v))
                    outside = outside * number(sq) ** (sign * setter)
                    inside = inside * number(v // (sq * sq)) ** (sign * setter)
                continue
            outside = outside * base ** (sign * (k // 2))
            if k % 2:
                inside = inside * base ** sign
    return outside * sqrt(together_(inside))


def together_(e):
    from .api import expand, together
    t = together(e)
    return expand(_core.numerator(t)) / expand(_core.denominator(t))


def _square_part(n: int) -> int:
    """The largest s with s^2 | n (trial division up to 10^4, enough for small contents)."""
    s, p = 1, 2
    while p * p <= n and p < 10**4:
        while n % (p * p) == 0:
            n //= p * p
            s *= p
        if n % p == 0:
            n //= p
        p += 1
    return s


def _simplify_root(v):
    from .api import expand, together
    t = together(v)
    return t if len(str(t)) <= len(str(expand(v))) else expand(v)


def _linear_parametric(polys, xs, params):
    """ParametricSolutions of a system linear in the unknowns with a unique generic solution (coefficients in
    Q(parameters)): one fraction-free elimination (algebra.solve_linear, ~30 us) in place of the lex Groebner basis of
    the general parametric path (~1 ms). The generic locus is the vanishing of the denominators of the solution; None
    when the system is not linear, has free unknowns or is inconsistent (the general path then decides)."""
    from .api import coefficients, expand, factor, free_symbols, numerator, together
    if len(polys) != len(xs):
        return None
    for e in polys:
        try:
            cs = coefficients(expand(e), list(xs))
        except UnsupportedDomainError:
            return None
        if any(sum(k) > 1 for k in cs):
            return None
    from .algebra import solve_linear
    try:
        sol = solve_linear(polys, xs)
    except Exception:  # noqa: BLE001
        return None
    if not sol.consistent or sol.free:
        return None
    vals = {x: together(sol[x]) for x in xs}
    conditions, seen = [], set()
    for v in vals.values():
        den = _core.denominator(v) if hasattr(_core, "denominator") else None
        if den is None:
            from .api import denominator
            den = denominator(v)
        if not free_symbols(den):
            continue
        fac = factor(den)
        for g in (fac.args if fac.kind == "mul" else [fac]):
            g = g.args[0] if g.kind == "pow" else g
            if free_symbols(g) and g not in seen:
                seen.add(g)
                conditions.append(g)
    t_val = together(sum((vals[x] for x in xs), number(0)))
    f = [-numerator(t_val), _core.denominator(t_val) if hasattr(_core, "denominator") else _denominator(t_val)]
    comp = (f, {x: ([vals[x]], number(1)) for x in xs})
    return ParametricSolutions(polys, xs, params, [], [comp], conditions, 0, params, {x: number(1) for x in xs})


def _denominator(e):
    from .api import denominator
    return denominator(e)


def _parametric(polys, xs, params) -> ParametricSolutions:
    from .algebra import groebner_basis, ideal_dimension
    from .api import coefficients, expand, factor, free_symbols, substitute, together
    T = symbol("T")
    first = None
    if params and len(polys) >= len(xs) > 1:
        # A square (or overdetermined) system is usually zero-dimensional over Q(parameters): the lex
        # basis with the first separating form T = x_1 shows it (a basis in shape position) without the
        # dimension computation at a random point, and the empty system ({1}) as well.
        G = groebner_basis(list(polys) + [T - xs[0]], list(xs) + [T], order="lex")
        if G == [number(1)]:
            return ParametricSolutions(polys, xs, params, [], [], [], -1, params)
        first = G
        shape = _shape(G, list(xs), T)
        univ = [g for g in G if not (set(free_symbols(g)) & set(xs))]
    if first is not None and shape is not None and len(univ) == 1:
        d, free, rest, wts = 0, [], list(xs), {xs[0]: number(1)}
    else:
        rng = random.Random(20261024)
        # Generic dimension and independent unknowns: at random parameter values.
        point = {p: number(rng.randint(10**6, 10**7)) for p in params}
        d, ind = ideal_dimension([expand(substitute(e, point)) for e in polys], xs) if point else ideal_dimension(polys, xs)
        if d < 0:
            return ParametricSolutions(polys, xs, params, [], [], [], -1, params)
        free = [x for x in xs if x in set(ind)]
        rest = [x for x in xs if x not in set(free)]
        if free:
            first = None
    allparams = list(params) + free
    # Separating forms: the unknowns themselves (in the given order), then linear combinations.
    weights = [{x: number(1)} for x in rest]
    weights += [{x: number(k + 1 + attempt * k * k) for k, x in enumerate(rest)} for attempt in range(4)]
    ready = first is not None and d == 0 and shape is not None and len(univ) == 1
    for wts in ([wts] if ready else weights):
        form = T - sum((w * x for x, w in wts.items()), number(0))
        if len(rest) == 1 and len(polys) == 1 and not free and list(wts) == rest and wts[rest[0]] == 1:
            # one polynomial equation in one unknown: the lex basis is {x - T, p(T)} (no Groebner computation)
            G = [rest[0] - T, substitute(polys[0], {rest[0]: T})]
        elif first is not None and (ready or wts is weights[0]):
            G = first  # computed above
        else:
            G = groebner_basis(list(polys) + [form], rest + [T], order="lex")
        if G == [number(1)]:
            return ParametricSolutions(polys, xs, allparams, free, [], [], d, params, wts)
        univ = [g for g in G if not (set(free_symbols(g)) & set(rest))]
        shape = _shape(G, rest, T)
        if shape is not None and len(univ) == 1:
            break
        if len(univ) == 1 and _is_squarefree(univ[0], T):
            continue  # m(T) squarefree: T does not separate the solutions; the next form
        if len(univ) == 1:  # not radical: with T separating, adding sqfree(m(T)) gives the radical
            g = _sqfree(univ[0], T)
            G = groebner_basis(list(polys) + [form, g], rest + [T], order="lex")
            shape = _shape(G, rest, T)
            univ = [g for g in G if not (set(free_symbols(g)) & set(rest))]
            if shape is not None and len(univ) == 1:
                break
    else:
        raise UnsupportedDomainError("solve: could not bring the parametric system into shape position")
    m = univ[0]
    from .api import coeff, degree, discriminant, resultant
    conditions = []
    for g in G:  # lex leading coefficients: where they do not vanish, the basis specialises
        c = g
        for v in rest + [T]:
            dv = degree(c, v)
            if dv > 0:
                c = coeff(c, v, dv)
        if set(free_symbols(c)) & set(allparams):
            conditions.append(c)
    fac = factor(m)
    parts = list(fac.args) if fac.kind == "mul" else [fac]
    components = []
    for part in parts:
        base = part.args[0] if part.kind == "pow" else part
        if T not in free_symbols(base):
            continue
        cs = coefficients(expand(base), T)
        deg = max(cs)
        f = [cs.get(k, number(0)) for k in range(deg + 1)]
        if set(free_symbols(f[-1])) & set(allparams):
            conditions.append(f[-1])
        xs_part = {}
        for x, (h, c) in shape.items():
            if deg < len(h):  # reduce h modulo f (pseudo-division over Q(parameters))
                h = _reduce_mod(h, f)
            xs_part[x] = (h, c)
        components.append((f, xs_part))
    # No two solutions merge: discriminants of the factors and their pairwise resultants.
    fpolys = [_poly(f, T) for f, _ in components]
    for i, fi in enumerate(fpolys):
        if len(components[i][0]) > 2:
            conditions.append(discriminant(fi, T))
        for fj in fpolys[i + 1:]:
            conditions.append(resultant(fi, fj, T))
    conditions = [c for c in conditions if set(free_symbols(c)) & set(allparams)]
    return ParametricSolutions(polys, xs, allparams, free, components, _dedupe(conditions), d, params, wts)


def _shape(G, rest, T):
    """{x: (h coefficients in T, c)} when every unknown has a basis element c*x + h(T), c
    free of the unknowns and T; None otherwise."""
    from .api import coefficients, expand, free_symbols, together
    out = {}
    for x in rest:
        cands = [g for g in G if x in free_symbols(g) and not (set(free_symbols(g)) & (set(rest) - {x}))]
        found = None
        for g in cands:
            cx = coefficients(expand(g), x)
            if max(cx) != 1 or T in free_symbols(cx[1]):
                continue
            h = cx.get(0, number(0))
            ht = coefficients(expand(h), T) if h != 0 else {0: number(0)}
            found = ([ht.get(k, number(0)) for k in range(max(ht) + 1)], cx[1])
            break
        if found is None:
            return None
        out[x] = ([-c for c in found[0]], found[1])  # x = -h(T)/c, stored as (-h, c)
    return out


def _is_squarefree(m, T):
    from .api import diff, gcd_poly
    return T not in _core.free_symbols(gcd_poly(m, diff(m, T)))


def _sqfree(m, T):
    from .api import expand, factor
    fac = factor(m)
    parts = list(fac.args) if fac.kind == "mul" else [fac]
    out = number(1)
    for part in parts:
        base = part.args[0] if part.kind == "pow" else part
        if T in _core.free_symbols(base):
            out = out * base
    return expand(out)


def _reduce_mod(h, f):
    from .api import together
    h = list(h)
    d = len(f) - 1
    while len(h) - 1 >= d and len(h) > 0:
        lead = together(h[-1] / f[-1])
        s = len(h) - 1 - d
        for k in range(d + 1):
            h[s + k] = together(h[s + k] - lead * f[k])
        h.pop()
        while len(h) > 1 and h[-1] == 0:
            h.pop()
    return h or [number(0)]


def _dedupe(cs):
    """The distinct non-constant factors of the conditions, primitive and up to sign."""
    from .api import factor
    out = []
    for c in cs:
        part = factor(c)
        for f in (list(part.args) if part.kind == "mul" else [part]):
            base = f.args[0] if f.kind == "pow" else f
            if base.is_number() or base in out or -base in out:
                continue
            out.append(base)
    return out


class AssumedSolutions:
    """Exact candidate solutions with residual conditions aligned with exact().

    Proved-false candidates are removed. Unknown conditions remain explicit;
    numerical/spectral methods are intentionally not delegated to an unfiltered
    underlying result. Use the original solver without assumptions for those.
    """
    def __init__(self, rows, conditions, facts):
        self._rows = rows
        self.conditions = tuple(conditions)
        self.assumptions = facts

    def exact(self):
        """Return exact candidates; conditions[k] applies to candidate k."""
        return [dict(row) for row in self._rows]

    def __len__(self):
        return len(self._rows)


@_accepts_budget
def solve(equations, unknowns, *, assumptions=None, report=False, domain=None, principal=False):
    """Solve polynomial equations, optionally filtering under scoped assumptions.

    With facts, returns AssumedSolutions with exact candidates and residual
    conditions. Without facts, the existing Solutions/ParametricSolutions API is
    unchanged. report=True retains input restrictions and per-candidate conditions.
    """
    from . import api
    from .assumptions import Assumptions, current_assumptions, filter_solutions
    from .domain import domain_info
    facts = Assumptions(current_assumptions(), assumptions)
    equations = list(equations)
    unknowns = list(unknowns)
    from . import transsolve      # C5a: non-polynomial equations (and domain=) go to transsolve
    if domain is not None or transsolve.is_nonpolynomial(equations, unknowns):
        value = transsolve.solve_nonpolynomial(equations, unknowns, domain=domain or "complexes",
                                               principal=principal, assumptions=assumptions)
        return {"value": value, "assumptions": list(facts.predicates), "residual_assumptions": list(facts.residual),
                "required_conditions": [], "solution_conditions": list(value.conditions)} if report else value
    required = []
    if facts.predicates or report:
        for e in equations:
            parts = e if isinstance(e, tuple) else [e]
            for p in parts:
                if isinstance(p, str):
                    parts_ = p.split("==")
                    required += [c for part in parts_ for c in domain_info(parse(part)).conditions()]
                else:
                    required += domain_info(p).conditions()
            if len(unknowns) == 1:
                u = symbol(unknowns[0]) if isinstance(unknowns[0], str) else unknowns[0]
                if isinstance(e, str):
                    pair = e.split("==")
                    form = parse(pair[0]) - parse(pair[1]) if len(pair) == 2 else parse(e)
                elif isinstance(e, tuple):
                    form = _as_expr(e[0]) - _as_expr(e[1])
                else:
                    form = _as_expr(e)
                try:
                    cs = api.coefficients(api.numerator(api.together(form)), u)
                    leading = cs[max(cs)] if cs else number(0)
                    if api.free_symbols(leading):
                        required.append(api.ne(leading, 0))
                except UnsupportedDomainError:
                    pass
        if any(facts.ask(p) is False for p in required):
            raise UnsupportedDomainError("assumptions select an excluded or nongeneric solve domain; specialize the equations first")
    result = _solve_unscoped(equations, unknowns)
    if not facts.predicates and not report:
        return result
    if isinstance(result, ParametricSolutions):
        generic = [api.ne(c, 0) for c in result.conditions]
        if any(facts.ask(p) is False for p in generic):
            raise UnsupportedDomainError("assumptions select a nongeneric parameter locus; specialize the equations or use cases()")
        required += generic
    rows, residuals = filter_solutions(result.exact(), facts, required)
    value = AssumedSolutions(rows, residuals, facts)
    return {"value": value, "assumptions": list(facts.predicates), "residual_assumptions": list(facts.residual),
            "required_conditions": required, "solution_conditions": residuals} if report else value


def _solve_unscoped(equations, unknowns):
    """Solutions of a polynomial system with rational coefficients (equations are
    expressions equal to zero, or (lhs, rhs) pairs).

    Finitely many solutions and no parameters: :class:`Solutions` (exact, certified
    numeric and real solutions). Symbols that are not unknowns are parameters, and the
    independent unknowns of a positive-dimensional system are treated as parameters too:
    the result is then :class:`ParametricSolutions` (generic solutions over
    Q(parameters)).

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
    params = sorted({s for e in polys for s in _core.free_symbols(e)} - set(xs), key=str)
    if params:
        lin = _linear_parametric(polys, xs, params)       # Cramer-type elimination instead of a Groebner basis
        if lin is not None:
            return lin
        return _parametric(polys, xs, params)
    try:
        rur = _core.rur(polys, xs)
    except UnsupportedDomainError as e:
        if "multiplicity" in str(e):
            # solutions with multiplicity: the radical has the same solutions and a RUR
            return Solutions(xs, _core.rur(_zero_dimensional_radical(polys, xs), xs))
        if "positive-dimensional" not in str(e):
            raise
        return _parametric(polys, xs, [])
    return Solutions(xs, rur)


def _zero_dimensional_radical(polys, xs):
    """Generators of the radical of a zero-dimensional ideal over Q (Seidenberg's lemma): the ideal plus
    the square-free part of each variable's univariate eliminant (from an exact lex Groebner basis with
    that variable last)."""
    from .algebra import groebner_basis
    from .api import diff, gcd_poly, together
    extra = []
    for v in xs:
        order = [u for u in xs if u != v] + [v]
        basis = groebner_basis(polys, order, order="lex", probabilistic=False)
        uni = [g for g in basis if set(_core.free_symbols(g)) <= {v}]
        if not uni:
            raise UnsupportedDomainError("solve: the system is not zero-dimensional")
        p = uni[0]
        g = gcd_poly(p, diff(p, v))
        extra.append(together(p / g) if _core.free_symbols(g) else p)
    return list(polys) + extra

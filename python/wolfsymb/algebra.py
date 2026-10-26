"""Algebras with relations (V1 §5.5).

* ``quotient_ring``: commutative quotient rings and algebraic extensions over
  Q(i)(parameters), with canonical normal forms, inverses, minimal
  polynomials and branch selection for series (Zhukovsky variables).
* ``algebra``: noncommutative algebras given by generators and relations,
  with indexed generator families (Virasoro modes ``L(m)``), Ore generators
  acting on coefficients (shift and derivative operators), a confluence check
  and bounded completion.
* Built-in families: ``weyl_algebra``, ``lie_algebra``, ``clifford_algebra``,
  ``grassmann_algebra``, ``q_commuting_algebra``, ``q_oscillator``,
  ``shift_algebra``, ``differential_algebra``, ``virasoro_algebra``.
* ``series_weighted``: multivariate expansions truncated by weight.
"""

from __future__ import annotations

import re
from fractions import Fraction
from typing import Iterable, Mapping

from . import _core
from ._core import Expr, NCElement
from .api import I, _accepts_budget, _as_expr, _point, get_syntax, number, oo, parse, symbol

__all__ = [
    "QuotientRing", "quotient_ring", "Algebra", "NCElement", "algebra", "commutator", "anticommutator",
    "weyl_algebra", "lie_algebra", "clifford_algebra", "grassmann_algebra", "q_commuting_algebra",
    "q_oscillator", "shift_algebra", "differential_algebra", "virasoro_algebra", "series_weighted",
    "GradedSeries", "LinearSolution", "solve_linear",
]


def _dialect() -> str:
    return "mathematica" if get_syntax() == "mathematica" else "surface"


def _sym(x) -> Expr:
    return symbol(x) if isinstance(x, str) else x


# --------------------------------------------------------------------- quotient rings


class QuotientRing:
    """K[generators] / (relations) over K = Q(i)(parameters).

    Every symbol that is not a generator is a parameter, so dividing by
    parameters is allowed. ``reduce`` returns the canonical normal form, so
    two elements are equal in the ring exactly when their normal forms are
    identical.
    """

    def __init__(self, generators, relations, order: str = "lex", base=None, backend: str = "auto"):
        self.gens = tuple(_sym(g) for g in generators)
        self.base = tuple(_sym(b) for b in (base or ()))
        names = {str(s): s for s in self.gens + self.base}
        rels = [parse(r, symbols=names) if isinstance(r, str) else _as_expr(r) for r in relations]
        if self.base:
            allowed = set(self.gens + self.base)
            for r in rels:
                extra = [s for s in _core.free_symbols(r) if s not in allowed]
                if extra:
                    raise ValueError(f"relation {r} uses symbols outside generators and base: {extra}")
        self.backend = self._choose_backend(backend, rels, order)
        if self.backend == "buchberger":
            self._ring = _core.QuotientRing(list(self.gens), rels, order)
        else:
            from . import external
            if self.backend == "msolve":
                basis = external.msolve_basis(self.gens, rels)
            else:
                basis = external.singular_basis(self.gens, rels, order)
            self._ring = _core.QuotientRing.from_basis(list(self.gens), rels, basis, order)

    def _choose_backend(self, backend, rels, order):
        """auto and buchberger: the native engine (F4 for rational coefficients, the
        generic Buchberger over Q(i)(parameters) otherwise); msolve and Singular on request."""
        from . import external
        has_i = any(re.search(r"\bI\b", _core.to_text(r, "surface")) for r in rels)  # the imaginary unit, not a name containing I
        params = set()
        for r in rels:
            params |= set(_core.free_symbols(r))
        params -= set(self.gens)
        msolve_ok = not has_i and not params and order == "degrevlex" and external.available("msolve")
        singular_ok = not has_i and external.available("Singular")
        if backend in ("auto", "native"):
            return "buchberger"
        if backend == "msolve" and not msolve_ok:
            raise ValueError("msolve needs rational coefficients, no parameters, degrevlex order and the msolve binary")
        if backend == "singular" and not singular_ok:
            raise ValueError("Singular needs real coefficients and the Singular binary")
        if backend not in ("buchberger", "msolve", "singular"):
            raise ValueError(f"unknown backend {backend!r}")
        return backend

    @property
    def basis(self) -> list[Expr]:
        """Reduced Groebner basis over Q(i)(parameters)."""
        return list(self._ring.basis)

    @property
    def relations(self) -> list[Expr]:
        return list(self._ring.relations)

    @property
    def order(self) -> str:
        return self._ring.order

    @property
    def trivial(self) -> bool:
        """True when the relations generate the whole ring (1 = 0)."""
        return self._ring.trivial

    @property
    def dimension(self) -> int | None:
        """Dimension over Q(i)(parameters), or None when infinite."""
        return self._ring.dimension()

    def standard_monomials(self) -> list[Expr]:
        return list(self._ring.standard_monomials())

    def reduce(self, e) -> Expr:
        """Canonical normal form (denominators in generators are inverted)."""
        return self._ring.reduce(self._coerce(e))

    __call__ = reduce

    def is_zero(self, e) -> bool:
        return self._ring.is_zero(self._coerce(e))

    def equal(self, a, b) -> bool:
        return self.is_zero(self._coerce(a) - self._coerce(b))

    def inverse(self, e) -> Expr:
        return self._ring.inverse(self._coerce(e))

    def minimal_polynomial(self, e, t="t") -> Expr:
        """Minimal polynomial of e over Q(i)(parameters) in the variable t."""
        return self._ring.minimal_polynomial(self._coerce(e), _sym(t))

    def branch(self, gen, var, point=oo, leading=None, order=6):
        """The root of gen's defining polynomial selected by its leading
        behaviour, as a series in the parameter ``var`` at ``point``."""
        if leading is None:
            raise ValueError("branch needs the leading behaviour, for example leading=u/g")
        p, inf = _point(point, None)
        return self._ring.branch(_sym(gen), var, p if p is not None else _as_expr(0), inf,
                                 self._coerce(leading), _as_expr(order))

    def series(self, e, var, point=oo, order=6, branches: Mapping | None = None):
        """Series of a ring element with generators replaced by the chosen
        branches ({generator: leading behaviour}); precision is certified."""
        p, inf = _point(point, None)
        br = [(_sym(g), self._coerce(lead)) for g, lead in (branches or {}).items()]
        return self._ring.series(self._coerce(e), var, p if p is not None else _as_expr(0), inf,
                                 _as_expr(order), br)

    def _coerce(self, e) -> Expr:
        if isinstance(e, str):
            return parse(e, symbols={str(s): s for s in self.gens + self.base})
        return _as_expr(e)

    def __repr__(self) -> str:
        return f"QuotientRing({list(self.gens)}, {self.basis}, order={self.order!r})"


@_accepts_budget
def quotient_ring(generators, relations, base=None, order: str = "lex", backend: str = "auto") -> QuotientRing:
    """Commutative quotient ring K[generators]/(relations), K = Q(i)(parameters).

    >>> xp, xm, u, g = symbols("xp xm u g")
    >>> R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])
    >>> R.reduce(xp + 1/xp)
    (u + I/2) / g
    """
    return QuotientRing(generators, relations, order=order, base=base, backend=backend)


# --------------------------------------------------------------------- noncommutative algebras

_GEN_SPEC = re.compile(r"^\s*([A-Za-z][A-Za-z0-9]*)\s*(?:\((.*)\))?\s*$")


def _family(spec) -> tuple[str, int]:
    if isinstance(spec, tuple):
        return str(spec[0]), int(spec[1])
    if isinstance(spec, Expr):
        return str(spec), 0
    m = _GEN_SPEC.match(spec)
    if not m:
        raise ValueError(f"bad generator specification {spec!r}")
    name, args = m.group(1), m.group(2)
    return name, (0 if args is None or not args.strip() else len(args.split(",")))


class Algebra:
    """A noncommutative algebra: generators, relations and Ore data.

    Elements (``NCElement``) multiply noncommutatively with ``*`` and are
    always in normal form, so ``==`` decides equality when the rewriting
    system is confluent (see ``check_confluence``).
    """

    def __init__(self, generators, relations=(), ore: Mapping | None = None, characteristic: int = 0,
                 complete: bool = False, max_degree: int = 6, label_range: int = 3, max_new_rules: int = 50,
                 dialect: str | None = None, coefficients: "QuotientRing | None" = None):
        fams = [_family(g) for g in generators]
        self._alg = _core.nc_algebra(fams, characteristic, None)
        self.families = tuple(fams)
        if coefficients is not None:
            self._alg.set_coefficient_ring(coefficients._ring)
        for name, spec in (ore or {}).items():
            self._set_ore(name, spec)
        d = dialect or _dialect()
        for r in relations:
            if isinstance(r, NCElement):
                self._alg.add_relation_text(r.to_text("surface") + " = 0", "surface")
            else:
                self._alg.add_relation_text(r, d)
        self.completion = None
        if complete:
            self.completion = self._alg.check_confluence(max_degree, label_range, True, max_new_rules)

    def _set_ore(self, name: str, spec):
        var, kind = spec
        var = _sym(var)
        if isinstance(kind, str) and kind in ("derivation", "d", "diff"):
            self._alg.set_ore(name, var, None, True)
        else:
            self._alg.set_ore(name, var, _as_expr(kind) if not isinstance(kind, str) else parse(kind), False)

    @property
    def gens(self) -> tuple[NCElement, ...]:
        """The generators without labels, in declaration order."""
        return tuple(self.gen(n) for n, k in self.families if k == 0)

    def gen(self, name: str, *labels: int) -> NCElement:
        """A generator, e.g. ``A.gen("L", -2)`` for an indexed family."""
        return _core.nc_gen(self._alg, name, [int(l) for l in labels])

    def __getattr__(self, name: str):
        if name.startswith("_"):
            raise AttributeError(name)
        for n, k in self.families:
            if n == name:
                return self.gen(n) if k == 0 else (lambda *labels: self.gen(n, *labels))
        raise AttributeError(name)

    def __call__(self, x) -> NCElement:
        """An element from text, an expression (sums of coefficient * ncmul(...)) or a scalar."""
        if isinstance(x, NCElement):
            return x
        if isinstance(x, str):
            return _core.nc_parse(self._alg, x, _dialect())
        return _core.nc_from_expr(self._alg, _as_expr(x))

    def parse(self, text: str, dialect: str | None = None) -> NCElement:
        return _core.nc_parse(self._alg, text, dialect or _dialect())

    def one(self) -> NCElement:
        return self(1)

    def zero(self) -> NCElement:
        return self(0)

    def check_confluence(self, max_degree: int = 6, label_range: int = 3) -> dict:
        """Check every critical overlap up to ``max_degree`` (family labels in
        [-label_range, label_range]); returns {confluent, checked, failures, complete,
        proved, proof}. ``proved`` is True when confluence holds for all labels: with finitely
        many generators a complete check covers every critical overlap (Bergman's diamond
        lemma); with indexed families prove_confluence() must establish it (the window check
        alone is a test, not a proof). ``proof`` names the argument."""
        rep = self._alg.check_confluence(max_degree, label_range, False, 0)
        rep["proved"], rep["proof"] = False, None
        if rep["confluent"]:
            if rep["complete"] and all(k == 0 for _, k in self.families):
                rep["proved"], rep["proof"] = True, "all critical overlaps (finitely many generators)"
            else:
                pr = self.prove_confluence()
                if pr["proved"]:
                    rep["proved"], rep["proof"] = True, pr["method"]
        return rep

    def prove_confluence(self) -> dict:
        """Proof of confluence for all labels (Lie-type relations): returns {proved,
        method, reason}.

        Applies when the algebra is given by bracket templates [X, Y] = X Y - s Y X with
        s = +-1 and right-hand sides linear in the generators (plus scalars), every pair of
        families has one template with plain label variables, and there are no word rules
        and no Ore data, in characteristic 0. The templates then define a Lie superalgebra
        (parities from the signs) and the normal forms are its PBW monomials exactly when
        the brackets are graded antisymmetric and satisfy the graded Jacobi identity
        (Bergman's diamond lemma; for odd X also [X, [X, X]] = 0, implied in characteristic 0).
        Both are checked with symbolic labels: every coefficient is a polynomial times
        products of delta(linear form), and each polynomial must vanish on the subspace where
        its delta arguments vanish (a sufficient condition, so "proved" is never wrong).
        """
        return _prove_lie_confluence(self)

    @property
    def rules(self) -> list:
        """Word rules as (word as a list of generators, right-hand side)."""
        return self._alg.rules()

    @property
    def characteristic(self) -> int:
        return self._alg.characteristic

    def __repr__(self) -> str:
        gens = ", ".join(n if k == 0 else f"{n}({k} labels)" for n, k in self.families)
        return f"Algebra({gens})"


def algebra(generators, relations=(), ore: Mapping | None = None, characteristic: int = 0,
            complete: bool = False, max_degree: int = 6, label_range: int = 3,
            max_new_rules: int = 50, dialect: str | None = None, coefficients=None) -> Algebra:
    """A noncommutative algebra.

    ``generators`` lists names in their order (earlier generators come first
    in normal-ordered words); an indexed family is written ``"L(m)"`` (one
    integer label) or ``"J(a, m)"``. ``relations`` are strings:

    * ``"comm(X, Y) = R"`` and ``"anticomm(X, Y) = R"``, also with pattern
      labels: ``"comm(L(m), L(n)) = (m - n)*L(m + n) + c/12*(m^3 - m)*delta(m + n)"``;
    * ``"X*Y = q*Y*X + R"`` (exchange relations);
    * any ``"lhs = rhs"`` or ``"expr"`` (= 0) on concrete generators.

    ``ore={"S": ("u", I)}`` makes S a shift, S*f(u) = f(u + I)*S;
    ``ore={"D": ("x", "derivation")}`` makes D*f(x) = f(x)*D + f'(x).
    ``complete=True`` runs a bounded Knuth-Bendix completion.
    ``coefficients=R`` reduces coefficients in the quotient ring R (for
    example Zhukovsky variables as coefficients of shift operators).
    """
    return Algebra(generators, relations, ore, characteristic, complete, max_degree, label_range,
                   max_new_rules, dialect, coefficients)


def commutator(a: NCElement, b: NCElement) -> NCElement:
    return a * b - b * a


def anticommutator(a: NCElement, b: NCElement) -> NCElement:
    return a * b + b * a


# --------------------------------------------------------------------- built-in families


def weyl_algebra(modes: bool = False, hbar=1, names=("ad", "a")) -> Algebra:
    """Oscillator algebra [a, ad] = hbar. With ``modes=True`` the generators are
    families ad(i), a(i) with [a(i), ad(j)] = hbar*delta(i - j)."""
    cr, an = names
    h = str(hbar) if not isinstance(hbar, Expr) else _core.to_text(hbar, "surface")
    if modes:
        return algebra([f"{cr}(i)", f"{an}(i)"], [
            f"comm({an}(i), {cr}(j)) = ({h})*delta(i - j)",
            f"comm({an}(i), {an}(j)) = 0",
            f"comm({cr}(i), {cr}(j)) = 0",
        ], dialect="surface")
    return algebra([cr, an], [f"comm({an}, {cr}) = {h}"], dialect="surface")


def lie_algebra(generators, brackets: Mapping) -> Algebra:
    """Universal enveloping algebra with PBW normal ordering.

    ``brackets`` maps pairs of generator names to the bracket as text:
    ``lie_algebra(["e", "f", "h"], {("e", "f"): "h", ("h", "e"): "2*e", ("h", "f"): "-2*f"})``.
    Missing pairs commute.
    """
    names = [_family(g)[0] for g in generators]
    rels = []
    given = set()
    for (x, y), rhs in brackets.items():
        rhs = rhs if isinstance(rhs, str) else _core.to_text(_as_expr(rhs), "surface")
        rels.append(f"comm({x}, {y}) = {rhs}")
        given.add(frozenset((x, y)))
    for i, x in enumerate(names):
        for y in names[i + 1:]:
            if frozenset((x, y)) not in given:
                rels.append(f"comm({x}, {y}) = 0")
    return algebra(names, rels, dialect="surface")


def clifford_algebra(metric, name: str = "g") -> Algebra:
    """Clifford algebra {g_i, g_j} = 2*metric[i][j] on generators g0, g1, ..."""
    n = len(metric)
    names = [f"{name}{i}" for i in range(n)]
    rels = []
    for i in range(n):
        for j in range(i, n):
            v = metric[i][j]
            v = v if isinstance(v, str) else _core.to_text(_as_expr(v), "surface")
            rels.append(f"anticomm({names[i]}, {names[j]}) = 2*({v})")
    return algebra(names, rels, dialect="surface")


def grassmann_algebra(names) -> Algebra:
    """Anticommuting generators: t_i t_j = -t_j t_i, t_i^2 = 0."""
    names = names.split() if isinstance(names, str) else [str(n) for n in names]
    rels = [f"anticomm({a}, {b}) = 0" for i, a in enumerate(names) for b in names[i:]]
    return algebra(names, rels, dialect="surface")


def q_commuting_algebra(names, q="q") -> Algebra:
    """x_i x_j = q x_j x_i for i < j (the quantum plane for two generators)."""
    names = names.split() if isinstance(names, str) else [str(n) for n in names]
    qs = q if isinstance(q, str) else _core.to_text(_as_expr(q), "surface")
    rels = [f"{a}*{b} = ({qs})*{b}*{a}" for i, a in enumerate(names) for b in names[i + 1:]]
    return algebra(names, rels, dialect="surface")


def q_oscillator(q="q", names=("ad", "a")) -> Algebra:
    """q-oscillator a*ad - q*ad*a = 1."""
    cr, an = names
    qs = q if isinstance(q, str) else _core.to_text(_as_expr(q), "surface")
    return algebra([cr, an], [f"{an}*{cr} = ({qs})*{cr}*{an} + 1"], dialect="surface")


def shift_algebra(var="u", step=None, inverse: bool = True, name: str = "S") -> Algebra:
    """Shift operators: S*f(u) = f(u + step)*S (step = I by default), with the
    inverse ``Si`` (S*Si = Si*S = 1) unless ``inverse=False``."""
    step = I if step is None else _as_expr(step)
    v = _sym(var)
    if not inverse:
        return algebra([name], ore={name: (v, step)}, dialect="surface")
    inv = name + "i"
    return algebra([inv, name], [f"{name}*{inv} = 1", f"{inv}*{name} = 1"],
                   ore={name: (v, step), inv: (v, -step)}, dialect="surface")


def differential_algebra(var="x", name: str = "D") -> Algebra:
    """Differential operators: D*f(x) = f(x)*D + f'(x) (the Weyl algebra in
    operator form)."""
    return algebra([name], ore={name: (_sym(var), "derivation")}, dialect="surface")


def virasoro_algebra(c="c", name: str = "L") -> Algebra:
    """Virasoro algebra [L(m), L(n)] = (m - n) L(m + n) + c/12 (m^3 - m) delta(m + n)."""
    cs = c if isinstance(c, str) else _core.to_text(_as_expr(c), "surface")
    return algebra([f"{name}(m)"], [
        f"comm({name}(m), {name}(n)) = (m - n)*{name}(m + n) + ({cs})/12*(m^3 - m)*delta(m + n)",
    ], dialect="surface")


# --------------------------------------------------------------------- linear systems


class LinearSolution(dict):
    """{unknown: value} for the pivot unknowns (values may contain the free
    unknowns), with ``free``, ``rank``, ``consistent`` and ``method``.
    An inconsistent system gives an empty mapping with ``consistent`` False."""

    def __init__(self, raw):
        super().__init__()
        self.consistent = raw["consistent"]
        self.free = list(raw["free"])
        self.rank = raw["rank"]
        self.method = raw["method"]
        self.nonzero_pivots = list(raw.get("nonzero_pivots", ()))
        if self.consistent:
            free = set(self.free)
            for u, v in zip(raw["unknowns"], raw["values"]):
                if u not in free:
                    self[u] = v

    def __repr__(self):
        if not self.consistent:
            return "LinearSolution(inconsistent)"
        return f"LinearSolution({dict(self)!r}, free={self.free!r})"


@_accepts_budget
def groebner_basis(polynomials, generators, order: str = "degrevlex", modulus: int | None = None,
                   probabilistic: bool = True) -> list[Expr]:
    """Reduced Groebner basis of the ideal generated by the polynomials, sorted by
    decreasing leading monomial. Over Q and F_p every element has leading coefficient 1;
    with parameters, every element is primitive over Q[parameters] instead.

    Rational coefficients use F4 (multi-modular over Q with a trace learned on the first
    prime; over F_p with ``modulus=p``, p < 2^31). Other symbols are parameters: the
    basis is then computed over Q(i)(parameters) by the generic engine, as for
    coefficients with I. Orders: "lex", "deglex", "degrevlex"; generators are ordered
    as given (the first is the largest).

    Over F_p the linear algebra is Monte-Carlo by default (random combinations of row
    blocks, a block ending after several combinations in a row vanish: failure probability
    below 1e-12 per block); ``probabilistic=False`` reduces every row exactly.

    >>> x, y = symbols("x y")
    >>> groebner_basis([x**2 + y**2 - 1, x - y], [x, y], order="lex")
    [x - y, y^2 - 1/2]
    """
    gens = [_sym(g) for g in generators]
    names = {str(s): s for s in gens}
    polys = [parse(p, symbols=names) if isinstance(p, str) else _as_expr(p) for p in polynomials]
    if modulus is not None and int(modulus) <= 0:
        raise ValueError("modulus must be a positive prime")
    return list(_core.groebner_basis(polys, gens, order, int(modulus or 0), bool(probabilistic)))


@_accepts_budget
def ideal_dimension(polynomials, generators) -> tuple[int, list[Expr]]:
    """(dimension, independent generators) of the ideal: the Krull dimension (the dimension
    of the solution set; 0 for finitely many solutions, -1 for none) and a largest set of
    generators that no leading monomial of the degrevlex basis involves alone (a maximal
    independent set, Kredel-Weispfenning). Rational coefficients only.

    >>> x, y, z = symbols("x y z")
    >>> ideal_dimension([x*y - 1, y*z], [x, y, z])
    (1, [x])
    """
    gens = [_sym(g) for g in generators]
    names = {str(s): s for s in gens}
    polys = [parse(p, symbols=names) if isinstance(p, str) else _as_expr(p) for p in polynomials]
    d, ind = _core.ideal_dimension(polys, gens)
    return int(d), list(ind)


@_accepts_budget
def solve_linear(equations, unknowns, method: str = "auto", modulus: int | None = None) -> LinearSolution:
    """Exact solution of a linear system (expressions equal to zero, or
    ``lhs == rhs`` pairs as tuples) with coefficients in Q(i)(parameters).

    ``method``: ``"auto"``, ``"modular"`` (numeric coefficients: elimination
    modulo primes, CRT and rational reconstruction), ``"interpolation"`` (one
    parameter: modular evaluation and rational interpolation) or
    ``"elimination"`` (exact Gauss-Jordan elimination with canonical rational
    entries), ``"dixon"`` (p-adic lifting, square numeric systems). Every solution is
    checked exactly before it is returned. ``modulus=p`` solves over F_p.
    """
    eqs = []
    for e in equations:
        if isinstance(e, tuple):
            eqs.append(_as_expr(e[0]) - _as_expr(e[1]))
        elif isinstance(e, str):
            eqs.append(parse(e))
        else:
            eqs.append(_as_expr(e))
    if modulus is None and eqs and eqs[0].context.characteristic:
        modulus = eqs[0].context.characteristic  # a context of characteristic p solves over F_p
    if modulus is not None:
        return LinearSolution(_core.solve_linear_mod(eqs, [_sym(u) for u in unknowns], int(modulus)))
    return LinearSolution(_core.solve_linear(eqs, [_sym(u) for u in unknowns], method))


# --------------------------------------------------------------------- weighted series


class GradedSeries:
    """A multivariate expansion truncated by weight: ``parts`` lists
    (weight, homogeneous part) in increasing weight; terms of weight above
    ``order`` are dropped."""

    def __init__(self, parts, order, total):
        self.parts = list(parts)
        self.order = order
        self._total = total

    def truncate(self) -> Expr:
        return self._total

    normal = truncate

    def part(self, weight) -> Expr:
        w = Fraction(weight)
        for k, e in self.parts:
            if k == w:
                return e
        return _as_expr(0)

    def __repr__(self) -> str:
        body = " + ".join(f"[{e}]" for _, e in self.parts) or "0"
        return f"{body} + O(weight > {self.order})"


@_accepts_budget
def series_weighted(expr, weights: Mapping, order=2, points: Mapping | None = None) -> GradedSeries:
    """Expansion keeping the terms of total weight <= order.

    ``weights`` maps variables to positive rational weights; ``points`` gives
    each variable's expansion point (0 by default, ``oo`` to expand in 1/x).
    For example ``series_weighted(f, {g: Fraction(1, 2), u: 1}, 3, points={u: oo})``
    counts g^2 like 1/u.
    """
    points = points or {}
    spec = []
    for v, w in weights.items():
        p, inf = _point(points.get(v, 0), None)
        spec.append((v, p if p is not None else _as_expr(0), inf, _as_expr(Fraction(w))))
    parts, o, total = _core.series_weighted(_as_expr(expr), spec, _as_expr(Fraction(order)))
    return GradedSeries(parts, o, total)


# ---------------------------------------------------------------- confluence proofs

def _prove_lie_confluence(A) -> dict:
    from .api import coeff, degree, expand, free_symbols, substitute, together

    def fail(reason):
        return {"proved": False, "method": "graded Jacobi identity", "reason": reason}

    alg = A._alg
    if alg.characteristic != 0:
        return fail("characteristic p")
    if alg.word_rule_count:
        return fail("word rules (not only brackets)")
    if alg.has_ore:
        return fail("Ore generators")
    fams = list(A.families)
    templates = alg.exchange_templates()
    # Skew relations X Y = lambda Y X without further terms: the two reductions of any
    # Z Y X give the same product of scalars times X Y Z.
    if templates and all(not rest for *_, rest in templates):
        for fx, vx, fy, vy, lam, rest in templates:
            if fx == fy and fams[fx][1]:
                if expand(substitute(lam, dict(zip(vy, vx)))) != 1:
                    return {"proved": False, "method": "skew relations",
                            "reason": "lambda(m, m) != 1: X(m)^2 is not a normal word"}
        return {"proved": True, "method": "skew relations", "reason": ""}
    T = {}
    for fx, vx, fy, vy, lam, rest in templates:
        if (fx, fy) in T:
            return fail("several templates for one pair of families")
        vars_ = list(vx) + list(vy)
        if any(v.kind != "symbol" for v in vars_) or len(set(vars_)) != len(vars_):
            return fail("template labels are not distinct variables")
        if lam not in (number(1), number(-1)):
            return fail("exchange coefficient other than +-1")
        for c, word in rest:
            if len(word) > 1:
                return fail("right-hand side of degree > 1")
        T[(fx, fy)] = (list(vx), list(vy), lam, rest)
    nf = len(fams)
    for f in range(nf):
        for g in range(f + 1):  # rewriting needs a rule for X > Y: family f >= g
            if (f, g) not in T and not (f == g and not fams[f][1]):  # X X needs none
                return fail(f"no relation for {fams[f][0]} and {fams[g][0]}")
    parity = [1 if (f, f) in T and T[(f, f)][2] == number(-1) else 0 for f in range(nf)]
    for (f, g), (_, _, lam, _) in T.items():
        if lam != number((-1) ** (parity[f] * parity[g])):
            return fail("signs inconsistent with a parity of the families")
    taken = {str(v) for t in T.values() for v in t[0] + t[1]}

    def fresh(prefix, k):
        out, i = [], 0
        while len(out) < k:
            name = f"{prefix}{i}"
            i += 1
            if name not in taken:
                out.append(symbol(name))
        return out

    labelsyms = set()

    def bracket(x, y):
        """[X, Y] as {None or (family, labels): coefficient}."""
        (f, lx), (g, ly) = x, y
        if (f, g) not in T:  # an unlabelled even generator with itself
            return {}
        vx, vy, lam, rest = T[(f, g)]
        sub = dict(zip(vx, lx))
        sub.update(zip(vy, ly))
        out = {}
        for c, word in rest:
            cc = substitute(c, sub)
            if word:
                (h, lab), = word
                key = (h, tuple(expand(substitute(e, sub)) for e in lab))
                if parity[h] != (parity[f] + parity[g]) % 2:
                    raise ValueError("bracket not homogeneous in parity")
            else:
                key = None
                if (parity[f] + parity[g]) % 2:
                    raise ValueError("odd bracket with a scalar term")
            out[key] = out.get(key, number(0)) + cc
        return out

    def is_zero_function(e):
        """e = sum P_S prod_{l in S} delta(l): every P_S vanishes where its deltas fire."""
        e = expand(e)
        if e == 0:
            return True
        terms = list(e.args) if e.kind == "add" else [e]
        groups = {}
        for t in terms:
            factors = list(t.args) if t.kind == "mul" else [t]
            rest, forms, dead = [], [], False
            for fct in factors:
                base, k = (fct.args[0], fct.args[1]) if fct.kind == "pow" else (fct, None)
                if base.kind == "call" and base.head.name == "delta":
                    arg = expand(base.args[0])
                    if arg.is_number():
                        if arg != 0:
                            dead = True
                        continue
                    forms.append(arg)
                else:
                    rest.append(fct)
            if dead:
                continue
            norm = set()
            for l in forms:
                syms = sorted(free_symbols(l), key=str)
                if any(degree(l, v) > 1 for v in syms):
                    raise ValueError("delta of a non-linear argument")
                lead = next(coeff(l, v, 1) for v in syms if coeff(l, v, 1) != 0)
                l = expand(l / lead)
                norm.add(l)
            key = tuple(sorted(norm, key=str))
            prod = number(1)
            for r in rest:
                prod = prod * r
            groups[key] = groups.get(key, number(0)) + prod
        for forms, P in groups.items():
            sub, ok = {}, True
            for l in forms:
                l = expand(substitute(l, sub))
                if l.is_number():
                    if l != 0:
                        ok = False  # no point where these deltas fire together
                        break
                    continue
                v = sorted(free_symbols(l) & labelsyms, key=str) or sorted(free_symbols(l), key=str)
                v = v[0]
                a = coeff(l, v, 1)
                val = expand(-(l - a * v) / a)
                sub = {k: expand(substitute(w, {v: val})) for k, w in sub.items()}
                sub[v] = val
            if not ok:
                continue
            if expand(together(substitute(P, sub))) != 0:
                return False
        return True

    def element_zero(el):
        return all(is_zero_function(c) for c in el.values())

    def gen(f, prefix):
        syms = fresh(prefix, fams[f][1])
        labelsyms.update(syms)
        return (f, tuple(syms))

    try:
        # Graded antisymmetry of each template within its family: R(m, n) = -s R(n, m).
        for f in range(nf):
            x, y = gen(f, "pa"), gen(f, "pb")
            if not fams[f][1]:
                continue
            s = (-1) ** (parity[f] * parity[f])
            a, b = bracket(x, y), bracket(y, x)
            diff = dict(a)
            for k, c in b.items():
                diff[k] = diff.get(k, number(0)) + s * c
            if not element_zero(diff):
                return fail(f"the bracket of {fams[f][0]} is not graded antisymmetric")
        # Graded Jacobi for every triple of families.
        def br(x, el):
            out = {}
            for key, c in el.items():
                if key is None:
                    continue
                for k2, c2 in bracket(x, key).items():
                    out[k2] = out.get(k2, number(0)) + c * c2
            return out

        for f1 in range(nf):
            for f2 in range(nf):
                for f3 in range(nf):
                    X, Y, Z = gen(f1, "ja"), gen(f2, "jb"), gen(f3, "jc")
                    p1, p2, p3 = parity[f1], parity[f2], parity[f3]
                    J = {}
                    for sign, outer, inner in (((-1) ** (p1 * p3), X, bracket(Y, Z)),
                                               ((-1) ** (p2 * p1), Y, bracket(Z, X)),
                                               ((-1) ** (p3 * p2), Z, bracket(X, Y))):
                        for k, c in br(outer, inner).items():
                            J[k] = J.get(k, number(0)) + sign * c
                    if not element_zero(J):
                        names = ", ".join(fams[f][0] for f in (f1, f2, f3))
                        return fail(f"Jacobi identity not established for {names}")
    except ValueError as e:
        return fail(str(e))
    return {"proved": True, "method": "graded Jacobi identity", "reason": ""}

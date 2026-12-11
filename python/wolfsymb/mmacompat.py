"""Mathematica-compatible script builtins for converted notebooks (the A3 bootstrap request, 2026-12-10).

What is here, by group (the script name is camelCase, the Mathematica head is in brackets):

* associations: ``association`` [Association, <|...|>], ``lookup`` [Lookup], ``keyWrap`` [Key],
  ``associationThread``, ``keyValueMap``, ``keyExistsQ``, ``keySelect``, ``keys``, ``values``, ``associationQ``;
  ``a[k] = v`` on an association updates it, ``f /@ a`` maps the values, ``Normal[a]`` gives the rules,
  ``Length[a]`` counts them and a scalar times an association scales its values.
* linear algebra modulo a prime (the computation is FLINT nmod_mat in C++, bindings/modular.cpp):
  ``matrixRankMod``, ``nullSpaceMod``, ``rowReduceMod``, ``linearSolveMod`` [MatrixRank, NullSpace, RowReduce,
  LinearSolve with Modulus -> p]; ``arrayRules`` [ArrayRules].
* series: ``bigO`` [O[x]^n], ``seriesCoefficient`` of a truncated series, exp/log/sqrt/sin/cos/sinh/cosh of a
  series, ``part`` of a series (SeriesData[x, x0, {c...}, nmin, nmax, den]), ``headOf`` [Head].
* polynomials: ``bernoulliB`` [BernoulliB], ``coefficientRules`` [CoefficientRules], ``exponent(p, x, List)``,
  and the converter mapping of InterpolatingPolynomial to the existing ``interpolatingPolynomial``.
* lists and tensors: ``outer`` to full depth, ``transpose(t, perm)``, ``reverse(t, levels)``, ``replacePart``,
  ``unitVector``, ``deleteDuplicatesBy``, ``extract``, ``rotateLeft``, ``rotateRight``; ``slotSeq``-lambdas
  (``f[{##}] &``) are built by the special form ``seqLam``.
* numbers and text: ``rationalize(x, dx)`` for exact x, ``findIntegerNullVector`` [FindIntegerNullVector, LLL
  in C++], ``toString(e, InputForm)``.

`install(script)` registers everything into the interpreter's tables; extended builtins keep their old behaviour
for the old argument shapes.
"""

from __future__ import annotations

from fractions import Fraction

from . import _core, api
from .errors import ScriptError, UnsupportedDomainError

__all__ = ["Association", "KeyWrap", "MathematicaForm", "install"]

_MISSING = object()


def _script():
    from . import script
    return script


def _mma_text(v) -> str:
    from .mathematica_bridge import to_mathematica_text
    return to_mathematica_text(v)


class MathematicaForm:
    """A value written verbatim in Mathematica text (``_`` in ArrayRules, ``Missing[...]``)."""

    def __init__(self, text: str):
        self.text = text

    def mathematica_text(self, conv=None) -> str:
        return self.text

    def __repr__(self):
        return self.text

    def __eq__(self, other):
        return isinstance(other, MathematicaForm) and other.text == self.text

    def __hash__(self):
        return hash(("MathematicaForm", self.text))


class KeyWrap:
    """Key[k]: k as one key (a list k is not a list of keys)."""

    def __init__(self, key):
        self.key = key

    def mathematica_text(self, conv=None) -> str:
        return f"Key[{(conv or _mma_text)(self.key)}]"

    def __repr__(self):
        return f"Key[{_script()._show(self.key)}]"


def _hkey(k):
    """A hashable form of a key: lists become tuples, Python ints exact numbers."""
    if isinstance(k, KeyWrap):
        k = k.key
    if isinstance(k, bool):
        return k
    if isinstance(k, int):
        return api.number(k)
    if isinstance(k, list):
        return ("list",) + tuple(_hkey(x) for x in k)
    if isinstance(k, tuple):        # Rule
        return (type(k).__name__,) + tuple(_hkey(x) for x in k)
    try:
        hash(k)
    except TypeError:
        raise ScriptError(f"{_script()._show(k)} cannot be an association key") from None
    return k


class Association:
    """An ordered key -> value table (Mathematica's Association); keys compare structurally."""

    __slots__ = ("_d",)

    def __init__(self, items=()):
        self._d = {}
        for k, v in items:
            self[k] = v

    def __setitem__(self, k, v):
        if isinstance(k, KeyWrap):
            k = k.key
        h = _hkey(k)
        self._d[h] = (self._d[h][0] if h in self._d else k, v)

    def get(self, k, default=_MISSING):
        hit = self._d.get(_hkey(k))
        if hit is not None:
            return hit[1]
        if default is _MISSING:
            return MathematicaForm(f'Missing["KeyAbsent", {_mma_text(k.key if isinstance(k, KeyWrap) else k)}]')
        return default

    def __call__(self, k):
        return self.get(k)

    def __contains__(self, k):
        return _hkey(k) in self._d

    def __len__(self):
        return len(self._d)

    def keys(self):
        return [k for k, _ in self._d.values()]

    def values(self):
        return [v for _, v in self._d.values()]

    def items(self):
        return list(self._d.values())

    def map_values(self, f):
        return Association((k, f(v)) for k, v in self._d.values())

    def _zip(self, other, op):
        b = _script()._broadcast
        if isinstance(other, Association):
            if list(self._d) != list(other._d):
                raise ScriptError("associations with different keys cannot be combined elementwise")
            return Association((k, b(op, v, w)) for (k, v), (_, w) in zip(self._d.values(), other._d.values()))
        return self.map_values(lambda v: b(op, v, other))

    def _rzip(self, other, op):
        b = _script()._broadcast
        return self.map_values(lambda v: b(op, other, v))

    __add__ = lambda s, o: s._zip(o, "+")
    __sub__ = lambda s, o: s._zip(o, "-")
    __mul__ = lambda s, o: s._zip(o, "*")
    __truediv__ = lambda s, o: s._zip(o, "/")
    __pow__ = lambda s, o: s._zip(o, "^")
    __radd__ = lambda s, o: s._rzip(o, "+")
    __rsub__ = lambda s, o: s._rzip(o, "-")
    __rmul__ = lambda s, o: s._rzip(o, "*")
    __rtruediv__ = lambda s, o: s._rzip(o, "/")

    def __neg__(self):
        return self.map_values(lambda v: _script()._negate(v))

    def __eq__(self, other):
        return isinstance(other, Association) and list(self._d) == list(other._d) and \
            all(_same(a[1], b[1]) for a, b in zip(self._d.values(), other._d.values()))

    __hash__ = None

    def mathematica_text(self, conv=None) -> str:
        conv = conv or _mma_text
        return "<|" + ", ".join(f"{conv(k)} -> {conv(v)}" for k, v in self._d.values()) + "|>"

    def __repr__(self):
        show = _script()._show
        return "<|" + ", ".join(f"{show(k)} -> {show(v)}" for k, v in self._d.values()) + "|>"


def _same(a, b):
    try:
        return _hkey(a) == _hkey(b)
    except ScriptError:
        return a is b


def _rules(v, where):
    """The (key, value) pairs of a rule, a list of rules or an association."""
    Rule = _script().Rule
    if isinstance(v, Association):
        return v.items()
    if isinstance(v, Rule):
        return [(v[0], v[1])]
    if isinstance(v, list):
        out = []
        for r in v:
            out.extend(_rules(r, where))
        return out
    raise ScriptError(f"{where}: expected rules or an association, got {_script()._show(v)}")


# ---------------------------------------------------------------- associations

def association(*args):
    """association(rules...) is Association[...]: later keys replace earlier values."""
    out = Association()
    for a in args:
        for k, v in _rules(a, "association"):
            out[k] = v
    return out


def lookup(a, key, default=_MISSING):
    """lookup(assoc, key, default) is Lookup[...]: a list of keys (not Key[{...}]) gives a list."""
    if isinstance(a, list) and a and all(isinstance(x, Association) for x in a):
        return [lookup(x, key, default) for x in a]
    if not isinstance(a, Association):
        a = association(a)
    if isinstance(key, list):
        return [a.get(k, default) for k in key]
    return a.get(key, default)


def association_thread(keys, values=None):
    """associationThread(keys, values) and associationThread(keys -> values)."""
    if values is None:
        Rule = _script().Rule
        if not isinstance(keys, Rule):
            raise ScriptError("associationThread(keys, values) or associationThread(keys -> values)")
        keys, values = keys[0], keys[1]
    if not isinstance(keys, list) or not isinstance(values, list) or len(keys) != len(values):
        raise ScriptError("associationThread: two lists of the same length are needed")
    return Association(zip(keys, values))


def key_value_map(f, a):
    call = _script()._call
    return [call(f, k, v) for k, v in _assoc(a, "keyValueMap").items()]


def key_exists_q(a, k):
    return k in _assoc(a, "keyExistsQ")


def key_select(a, f):
    s = _script()
    return Association((k, v) for k, v in _assoc(a, "keySelect").items() if s._truthy(s._call(f, k)))


def _assoc(a, where):
    if isinstance(a, Association):
        return a
    return association(a) if isinstance(a, (list, tuple)) else _bad(where, a)


def _bad(where, a):
    raise ScriptError(f"{where}: expected an association, got {_script()._show(a)}")


def keys(a):
    return _assoc(a, "keys").keys()


def values(a):
    return _assoc(a, "values").values()


# ---------------------------------------------------------------- linear algebra modulo p

def _modulus(p) -> str:
    s = _script()
    return str(s._int(p))


def _matrix_data(m, where):
    """(data, rows, cols) for _core.mod_matrix: SparseArray as triplets, nested lists dense."""
    from . import matrices
    if isinstance(m, matrices.PackedMatrix):
        m = m.normal()
    if isinstance(m, matrices.SparseArray):
        if len(m.shape) != 2:
            raise UnsupportedDomainError(f"{where}: a matrix is needed")
        items = list(m.entries.items())
        return ([k[0] for k, _ in items], [k[1] for k, _ in items], [v for _, v in items]), m.shape[0], m.shape[1]
    if not isinstance(m, list) or not m or not all(isinstance(r, list) for r in m):
        raise ScriptError(f"{where}: a matrix (a list of rows or a SparseArray) is needed")
    n = len(m[0])
    if any(len(r) != n for r in m):
        raise ScriptError(f"{where}: the rows have different lengths")
    return m, len(m), n


def matrix_rank_mod(m, p):
    data, r, c = _matrix_data(m, "MatrixRank")
    return api.number(_core.mod_matrix("rank", data, r, c, _modulus(p)))


def _numbers(rows):
    cache = {}

    def num(k):
        v = cache.get(k)
        if v is None:
            v = cache[k] = api.number(k)
        return v
    return [[num(k) for k in row] for row in rows]


def null_space_mod(m, p):
    data, r, c = _matrix_data(m, "NullSpace")
    return _numbers(_core.mod_matrix("null", data, r, c, _modulus(p)))


def row_reduce_mod(m, p):
    data, r, c = _matrix_data(m, "RowReduce")
    return _numbers(_core.mod_matrix("rref", data, r, c, _modulus(p)))


def linear_solve_mod(m, b, p):
    data, r, c = _matrix_data(m, "LinearSolve")
    vector = not (isinstance(b, list) and b and isinstance(b[0], list))
    out = _core.mod_matrix("solve", data, r, c, _modulus(p), b, vector)
    if out is None:
        raise UnsupportedDomainError("LinearSolve: the system has no solution modulo the given prime")
    return [api.number(k) for k in out] if vector else _numbers(out)


def array_rules(a, default=0):
    """arrayRules(array): {{i, j, ...} -> value, ..., {_, _, ...} -> default} for the entries != default."""
    from . import matrices
    s = _script()
    Rule = s.Rule
    d = s._num(default)
    out = []
    if isinstance(a, matrices.SparseArray):
        shape = a.shape
        for k, v in sorted(a.entries.items()):
            if not (isinstance(v, api.Expr) and v == d):
                out.append(Rule(([api.number(i + 1) for i in k], v)))
    else:
        dims = s._dimensions(a) if isinstance(a, list) else []
        if not dims:
            raise ScriptError("arrayRules: a list or a SparseArray is needed")
        shape = dims

        def walk(v, idx):
            if len(idx) == len(dims):
                if not (isinstance(s._num(v), api.Expr) and s._num(v) == d):
                    out.append(Rule(([api.number(i) for i in idx], v)))
                return
            for i, x in enumerate(v, 1):
                walk(x, idx + [i])
        walk(a, [])
    out.append(Rule(([MathematicaForm("_")] * len(shape), d)))
    return out


# ---------------------------------------------------------------- series

def _is_series(v):
    return isinstance(v, _core.Series)


def big_o(x, n=1, x0=0):
    """bigO(x, n, x0) is O[x, x0]^n: the zero series with remainder O((x - x0)^n)."""
    s = _script()
    k = s._int(n)
    return api.series(api.number(0), s._num(x), s._num(x0), k - 1)


def _series_fn(name, f):
    """f applied to a truncated series: f(N + O(x^r)) = series of f(N) through x^(r-1) (N regular at x0)."""
    analytic = name in ("exp", "sin", "cos", "sinh", "cosh")

    def g(*a):
        if len(a) == 1 and _is_series(a[0]):
            ser = a[0]
            r = ser.remainder_exponent
            if r is None or Fraction(r).denominator != 1:
                raise UnsupportedDomainError(f"{name} of a series with a fractional or missing order")
            nrm = ser.normal()
            terms = ser.terms()
            low = min((e for e, c in terms if c != 0), default=None)
            if low is not None and low < 0:
                raise UnsupportedDomainError(f"{name} of a series with a pole is not supported")
            if not analytic and (low is None or low > 0):
                raise UnsupportedDomainError(f"{name} of a series that vanishes at the expansion point")
            return api.series(f(nrm), ser.var, ser.point, int(r) - 1)
        return f(*a)
    return g


def series_coefficient(orig):
    def g(e, spec, *rest):
        if _is_series(e) and not isinstance(spec, list):
            s = _script()
            n = s._fraction(spec)
            if n is None:
                raise ScriptError("seriesCoefficient(series, n): n must be a number")
            r = e.remainder_exponent
            if r is not None and n >= Fraction(r):
                return api.symbol("Indeterminate")
            for k, c in e.terms():
                if Fraction(k) == n:
                    return c
            return api.number(0)
        if isinstance(e, list) and not isinstance(spec, list):
            return [g(x, spec, *rest) for x in e]
        if orig is None:
            raise ScriptError(f"seriesCoefficientAt: expected a truncated series, got {_script()._show(e)}")
        return orig(e, spec, *rest)
    return g


def series_coefficient_at(ser, n):
    """seriesCoefficientAt(series, n): the coefficient of (x - x0)^n in a truncated series (Indeterminate at or
    beyond its order); a list of series gives a list."""
    return series_coefficient(None)(ser, n)


def _series_data(ser):
    """[x, x0, {c...}, nmin, nmax, den] of Mathematica's SeriesData."""
    from math import lcm
    terms = [(Fraction(k), c) for k, c in ser.terms() if c != 0]
    r = ser.remainder_exponent
    exps = [k for k, _ in terms] + ([Fraction(r)] if r is not None else [])
    den = lcm(*[k.denominator for k in exps]) if exps else 1
    nmax = int(Fraction(r) * den) if r is not None else (int(max(k for k, _ in terms) * den) + 1 if terms else 0)
    nmin = int(min(k for k, _ in terms) * den) if terms else nmax
    table = {int(k * den): c for k, c in terms}
    coeffs = [table.get(i, api.number(0)) for i in range(nmin, nmax)]
    return [ser.var, ser.point, coeffs, api.number(nmin), api.number(nmax), api.number(den)]


def part(orig):
    def g(v, *idx):
        if _is_series(v) and idx:
            return orig(_series_data(v), *idx)
        if isinstance(v, Association) and idx:
            return orig(v.values(), *idx)
        return orig(v, *idx)
    return g


def head_of(v):
    """headOf(e) is Head[e] (Mathematica names)."""
    from . import matrices
    s = _script()
    if isinstance(v, bool):
        return api.symbol("Symbol")
    if _is_series(v):
        return api.symbol("SeriesData")
    if isinstance(v, Association):
        return api.symbol("Association")
    if isinstance(v, list):
        return api.symbol("List")
    if isinstance(v, str):
        return api.symbol("String")
    if isinstance(v, s.Rule):
        return api.symbol("Rule")
    if isinstance(v, matrices.SparseArray):
        return api.symbol("SparseArray")
    if isinstance(v, int):
        return api.symbol("Integer")
    if isinstance(v, api.Ball):
        return api.symbol("Real")
    if isinstance(v, api.Expr):
        if v.kind == "number":
            f = s._fraction(v)
            if f is None:
                return api.symbol("Complex")
            return api.symbol("Integer" if f.denominator == 1 else "Rational")
        if v.kind == "symbol":
            return api.symbol("Symbol")
        if v.kind == "add":
            return api.symbol("Plus")
        if v.kind == "mul":
            return api.symbol("Times")
        if v.kind == "pow":
            return api.symbol("Power")
        text = api.to_mathematica(v)
        name = text.split("[", 1)[0]
        return api.symbol(name if name.isidentifier() else "Symbol")
    return api.symbol(type(v).__name__)


# ---------------------------------------------------------------- polynomials

def bernoulli_b(n, x=None):
    s = _script()
    k = s._fraction(n)
    if k is None or k.denominator != 1 or k < 0:
        args = [s._num(n)] + ([] if x is None else [s._num(x)])
        return api.function("BernoulliB", len(args))(*args)
    return _core.bernoulli_b(int(k)) if x is None else _core.bernoulli_b(int(k), s._num(x))


def _monomials(p, xs):
    """{exponent tuple: coefficient} of a polynomial in xs (non-negative integer exponents)."""
    if not xs:
        return {(): p} if p != 0 else {}
    out = {}
    for e, c in api.coefficients(p, xs[0]).items():
        if Fraction(e).denominator != 1 or e < 0:
            raise UnsupportedDomainError(f"coefficientRules: not a polynomial in {xs[0]}")
        for rest, d in _monomials(c, xs[1:]).items():
            out[(int(e),) + rest] = d
    return out


def _rational_monomials(p, xs):
    """{exponents: coefficient} with each coefficient a normalised rational function of the other symbols,
    computed from p = N/D by expanding N only (no swell from expanding terms over many denominators);
    None when that path does not apply (then the expanded form is used)."""
    if not isinstance(p, api.Expr) or not all(isinstance(x, api.Expr) for x in xs):
        return None
    try:
        pairs = _core.coefficients_rational(p, xs)
    except (UnsupportedDomainError, ValueError, TypeError):
        return None
    out = {}
    for k, c in pairs:
        if any(e < 0 for e in k):
            raise UnsupportedDomainError(f"coefficientRules: not a polynomial in {xs[[e < 0 for e in k].index(True)]}")
        out[tuple(k)] = c
    return out


def coefficient_rules(p, xs=None, order=None):
    """coefficientRules(p, vars) is CoefficientRules[p, vars]: {exponents} -> coefficient, in decreasing
    lexicographic order of the exponent vectors (Mathematica's default "Lexicographic")."""
    s = _script()
    if isinstance(p, list):
        raise UnsupportedDomainError("coefficientRules: lists of polynomials are not supported")
    p = s._num(p)
    if xs is None:
        p = api.expand(p)
        xs = s._variables(p)
    xs = xs if isinstance(xs, list) else [xs]
    xs = [s._num(x) for x in xs]
    mons = _rational_monomials(p, xs)
    if mons is None:
        mons = _monomials(api.expand(p), xs)
    key = None
    if order is not None and str(order) not in ("Lexicographic",):
        name = str(order)
        if name == "DegreeLexicographic":
            key = lambda e: (sum(e), e)
        elif name == "DegreeReverseLexicographic":
            key = lambda e: (sum(e), tuple(-x for x in reversed(e)))
        else:
            raise UnsupportedDomainError(f"coefficientRules: unknown monomial order {name}")
    ordered = sorted(mons, key=key, reverse=True) if key else sorted(mons, reverse=True)
    return [s.Rule(([api.number(e) for e in exps], mons[exps])) for exps in ordered]


def exponent(orig):
    def g(e, x, h=None):
        if h is None:
            return orig(e, x)
        s = _script()
        name = h.name if isinstance(h, api.Expr) and h.kind == "symbol" else str(h)
        if isinstance(e, list):
            return [g(v, x, h) for v in e]
        cs = api.coefficients(api.expand(s._num(e)), s._num(x))
        ks = sorted(Fraction(k) for k, c in cs.items() if c != 0)
        nums = [api.rational(k.numerator, k.denominator) for k in ks]
        if name == "List":
            return nums
        if not nums:
            return -api.inf if hasattr(api, "inf") else api.symbol("Indeterminate")
        if name == "Min":
            return nums[0]
        if name == "Max":
            return nums[-1]
        raise UnsupportedDomainError(f"exponent(p, x, h): h must be List, Min or Max, not {name}")
    return g


# ---------------------------------------------------------------- lists and tensors

def outer(f, *ls):
    """outer(f, a, b, ...): f over every combination of the leaves of the nested lists a, b, ...
    (Mathematica's Outer to the full depth)."""
    call = _script()._call

    def leaves(v, done, rest):
        if isinstance(v, list):
            return [leaves(x, done, rest) for x in v]
        return go(done + [v], rest)

    def go(done, rest):
        if not rest:
            return call(f, *done)
        return leaves(rest[0], done, rest[1:])
    if not ls:
        raise ScriptError("outer(f, list1, list2, ...)")
    return go([], list(ls))


def _dims(t):
    dims = []
    while isinstance(t, list):
        dims.append(len(t))
        t = t[0] if t else None
    return dims


def _get(t, idx):
    for i in idx:
        t = t[i]
    return t


def _build(dims, f, prefix=()):
    if len(prefix) == len(dims):
        return f(prefix)
    return [_build(dims, f, prefix + (k,)) for k in range(dims[len(prefix)])]


def transpose(orig):
    def g(m, perm=None):
        if perm is None:
            return orig(m)
        s = _script()
        perm = [s._int(k) for k in (perm if isinstance(perm, list) else [perm])]
        dims = _dims(m)
        n = len(perm)
        if sorted(perm) != list(range(1, n + 1)) or len(dims) < n:
            raise ScriptError("transpose(t, perm): perm must be a permutation of 1 .. k, k <= the depth of t")
        out = [0] * n
        for k in range(n):
            out[perm[k] - 1] = dims[k]
        # element at index i of t goes to index j with j[perm[k] - 1] = i[k]
        return _build(out, lambda j: _get(m, [j[perm[k] - 1] for k in range(n)]))
    return g


def reverse(orig):
    def g(v, levels=None):
        if levels is None:
            return orig(v)
        s = _script()
        lv = {s._int(k) for k in (levels if isinstance(levels, list) else [levels])}

        def go(x, depth):
            if not isinstance(x, list):
                return x
            items = [go(y, depth + 1) for y in x]
            return items[::-1] if depth in lv else items
        return go(v, 1)
    return g


def _positions(spec):
    """A position spec as a list of index lists: 2, {1, 2} (one position) or {{1, 2}, {2, 1}}."""
    s = _script()
    if isinstance(spec, list):
        if spec and all(isinstance(p, list) for p in spec):
            return [[s._int(i) for i in p] for p in spec]
        return [[s._int(i) for i in spec]]
    return [[s._int(spec)]]


def replace_part(e, *rules):
    """replacePart(list, pos -> new, ...) is ReplacePart (positions as in Part; nested lists only)."""
    import copy
    s = _script()
    pairs = []
    for r in rules:
        for k, v in _rules(r, "replacePart"):
            pairs.append((k, v))
    out = copy.copy(e) if isinstance(e, list) else e

    def setp(t, idx, v):
        if not isinstance(t, list):
            raise ScriptError(f"replacePart: {s._show(t)} has no part {idx[0]}")
        t = list(t)
        i = idx[0]
        if i == 0 or abs(i) > len(t):
            raise ScriptError(f"replacePart: position {i} out of range")
        j = i - 1 if i > 0 else len(t) + i
        t[j] = v if len(idx) == 1 else setp(t[j], idx[1:], v)
        return t
    for k, v in pairs:
        for pos in _positions(k):
            out = setp(out, pos, v)
    return out


def unit_vector(n, k=None):
    s = _script()
    n, k = (2, s._int(n)) if k is None else (s._int(n), s._int(k))
    if not 1 <= k <= n:
        raise ScriptError("unitVector(n, k): 1 <= k <= n")
    return [api.number(1 if i == k else 0) for i in range(1, n + 1)]


def delete_duplicates_by(xs, f):
    s = _script()
    seen, out = set(), []
    for x in s._seq(xs):
        h = _hkey(s._call(f, x))
        if h not in seen:
            seen.add(h)
            out.append(x)
    return out


def extract(v, pos):
    s = _script()
    ps = _positions(pos)
    got = [s._part(v, [api.number(i) for i in p]) for p in ps]
    return got if isinstance(pos, list) and pos and all(isinstance(p, list) for p in pos) else got[0]


def take_while(xs, f):
    s = _script()
    out = []
    for x in s._seq(xs):
        if not s._truthy(s._call(f, x)):
            break
        out.append(x)
    return out


def length_while(xs, f):
    return api.number(len(take_while(xs, f)))


def array_depth(v):
    """arrayDepth(t): the number of levels of a full rectangular array (0 for a non-list)."""
    dims = _dims(v)

    def full(t, k):
        if k == len(dims):
            return True
        return isinstance(t, list) and len(t) == dims[k] and all(full(x, k + 1) for x in t)
    while dims and not full(v, 0):
        dims.pop()
    return api.number(len(dims))


def array_q(v):
    """arrayQ(t): t is a rectangular (full) nested list with non-list leaves."""
    if not isinstance(v, list):
        return False
    d = _dims(v)

    def ok(t, k):
        if k == len(d):
            return not isinstance(t, list)
        return isinstance(t, list) and len(t) == d[k] and all(ok(x, k + 1) for x in t)
    return ok(v, 0)


def part_at(v, idx):
    """partAt(e, {i, j, ...}) is e[[Sequence @@ {i, j, ...}]]."""
    s = _script()
    return s.BUILTINS["part"](v, *s._seq(idx))


def rotate_left(xs, n=1):
    s = _script()
    xs, k = list(s._seq(xs)), s._int(n)
    if not xs:
        return xs
    k %= len(xs)
    return xs[k:] + xs[:k]


def rotate_right(xs, n=1):
    return rotate_left(xs, -_script()._int(n))


class SeqFunction:
    """A pure function with ## (Mathematica's SlotSequence): any number of arguments; slotSeq is their list."""

    def __init__(self, it, body, env):
        self.it, self.body, self.env = it, body, env

    def __call__(self, *args):
        s = _script()
        env = self.env if isinstance(self.env, s.Scope) else None
        binds = {"slotSeq": list(args)}
        binds.update({f"s{k}": a for k, a in enumerate(args, 1)})
        return self.it.eval(self.body, s.Scope(env, binds))

    def __repr__(self):
        return "lambda(##)"


def _sp_seq_lam(it, args, env, attrs):
    if len(args) != 1:
        raise ScriptError("seqLam(body)")
    return SeqFunction(it, args[0], env)


def _sp_timed(it, args, env, attrs):
    """timed(e): {seconds, value of e} (Mathematica's AbsoluteTiming; Timing is the same wall-clock time)."""
    import time
    if len(args) != 1:
        raise ScriptError("timed(expression)")
    t0 = time.perf_counter()
    value = it.eval(args[0], env)
    dt = time.perf_counter() - t0
    return [api.rational(round(dt * 10 ** 6), 10 ** 6), api.symbol("Null") if value is None else value]


def _sp_set_case(orig):
    def g(it, args, env, attrs):
        lhs = args[0]
        if isinstance(lhs, dict) and lhs.get("head") and len(lhs.get("args", [])) == 1:
            s = _script()
            name = lhs["head"]
            owner = env.owner(name) if isinstance(env, s.Scope) else None
            table = owner if owner is not None else it.env
            target = table.get(name) if hasattr(table, "get") else None
            if isinstance(target, Association):
                key = it.eval(lhs["args"][0], env)
                value = it.eval(args[1], env)
                target[key] = value
                return value
        return orig(it, args, env, attrs)
    return g


# ---------------------------------------------------------------- numbers and text

def _to_fraction(v):
    """(Fraction, significant digits or None for exact) of a real number value."""
    from decimal import Decimal
    s = _script()
    if isinstance(v, api.Ball):
        if v._im != 0:
            raise ScriptError("a real number is needed")
        digits = len(v.real.lstrip("-").split("e")[0].replace(".", "").lstrip("0")) or 1
        return Fraction(Decimal(v.real)), digits
    if type(v).__name__ == "NumericValue":
        if Decimal(v.imag) != 0:
            raise ScriptError("a real number is needed")
        return Fraction(Decimal(v.real)), int(v.digits)
    f = s._fraction(v)
    if f is not None:
        return f, None
    if isinstance(v, api.Expr):
        b = api.evaluate(v, backend="arb", digits=60)
        return _to_fraction(b)[0], None
    raise ScriptError(f"expected a real number, got {s._show(v)}")


def rationalize(orig):
    def g(x, dx=None):
        s = _script()
        if dx is not None and not isinstance(x, list):
            f = s._fraction(x)
            if f is not None:
                d = s._fraction(dx)
                if d is None:
                    d = _to_fraction(dx)[0]
                r = f if d == 0 else s._simplest_between(f - abs(d), f + abs(d))
                return api.rational(r.numerator, r.denominator)
        return orig(x, dx)
    return g


def find_integer_null_vector(xs, bound=None):
    """findIntegerNullVector({x1, ..., xn}): integers a with a.x = 0 to the precision of x (LLL in C++);
    the last non-zero entry is positive. An optional bound limits the Euclidean norm of a."""
    s = _script()
    vals = [_to_fraction(v) for v in s._seq(xs)]
    n = len(vals)
    if n < 2:
        raise ScriptError("findIntegerNullVector: at least two numbers are needed")
    precs = [d for _, d in vals if d is not None]
    digits = min(precs) if precs else 60
    scale = 10 ** max(digits - 2, 4)
    rows = []
    for i, (x, _) in enumerate(vals):
        y = x * scale
        rows.append([api.number(1 if j == i else 0) for j in range(n)] + [api.number(round(y))])
    reduced = _core.lattice_reduce(rows)[0]
    xmax = max(abs(x) for x, _ in vals) or Fraction(1)
    tol = Fraction(10) ** (-(digits * 4) // 5) * max(xmax, 1)
    best = None
    for row in reduced:
        a = [int(str(c)) for c in row[:n]]
        if not any(a):
            continue
        res = abs(sum(ai * x for ai, (x, _) in zip(a, vals)))
        if res <= tol * max(abs(ai) for ai in a):
            if best is None or sum(ai * ai for ai in a) < sum(bi * bi for bi in best):
                best = a
    if best is None or (bound is not None and sum(ai * ai for ai in best) > _to_fraction(bound)[0] ** 2):
        raise UnsupportedDomainError("findIntegerNullVector: no integer null vector found at this precision")
    from math import gcd
    g = 0
    for ai in best:
        g = gcd(g, ai)
    best = [ai // g for ai in best]
    if [ai for ai in best if ai][-1] < 0:
        best = [-ai for ai in best]
    return [api.number(ai) for ai in best]


def to_string(orig):
    def g(x, form=None):
        if form is not None:
            name = form.name if isinstance(form, api.Expr) and form.kind == "symbol" else str(form)
            if name == "InputForm":
                return x if isinstance(x, str) else _mma_text(x)
            raise UnsupportedDomainError(f"toString(e, form): only InputForm is supported, not {name}")
        return orig(x)
    return g


# ---------------------------------------------------------------- extensions of existing builtins

def _is_all(i):
    return isinstance(i, api.Expr) and i.kind == "symbol" and i.name == "All"


def map_at(orig):
    """mapAt with All in a position ({All, 2}: part 2 of every element) and rules as {lhs, rhs}."""
    def g(f, xs, k):
        s = _script()
        positions = k if isinstance(k, list) and k and all(isinstance(q, list) for q in k) else \
            ([k] if isinstance(k, list) else None)
        if positions is None or not any(_is_all(i) for p in positions for i in p):
            return orig(f, xs, k)

        def at(v, pos):
            if not pos:
                return s._call(f, v)
            rule = isinstance(v, s.Rule)
            items = [v[0], v[1]] if rule else v
            if not isinstance(items, list):
                raise ScriptError(f"mapAt: {s._show(v)} has no parts")
            out = list(items)
            if _is_all(pos[0]):
                out = [at(x, pos[1:]) for x in out]
            else:
                j = s._int(pos[0])
                if j == 0 or abs(j) > len(out):
                    raise ScriptError(f"mapAt: position {j} out of range 1 .. {len(out)}")
                j = j - 1 if j > 0 else len(out) + j
                out[j] = at(out[j], pos[1:])
            return s.Rule((out[0], out[1])) if rule else out
        out = xs
        for pos in positions:
            out = at(out, list(pos))
        return out
    return g


def _extend_dot(orig):
    """dot of numerical vectors/matrices (balls from N): plain sums of products when the exact layer refuses."""
    def g(*ms):
        try:
            return orig(*ms)
        except UnsupportedDomainError:
            if not all(isinstance(m, list) for m in ms):
                raise
            b = _script()._broadcast

            def dot2(a, c):
                if a and isinstance(a[0], list):
                    return [dot2(row, c) for row in a]
                if len(a) != len(c):
                    raise ScriptError("dot: incompatible lengths")
                out = None
                for x, y in zip(a, c):
                    t = b("*", x, y)
                    out = t if out is None else b("+", out, t)
                return out if out is not None else api.number(0)
            out = ms[0]
            for m in ms[1:]:
                if m and isinstance(m[0], list) and not (out and isinstance(out[0], list)):
                    out = [dot2(out, col) for col in map(list, zip(*m))]
                elif m and isinstance(m[0], list):
                    cols = [list(c) for c in zip(*m)]
                    out = [[dot2(row, c) for c in cols] for row in out]
                else:
                    out = dot2(out, m)
            return out
    return g


def _extend_lattice_reduce(orig):
    """latticeReduce(m) (FLINT) and latticeReduce(m, "textbook") (delta 3/4, Mathematica's basis)."""
    def g(m, method=None):
        return orig(m) if method is None else orig(m, method=str(method))
    return g


def _extend_length(orig):
    return lambda v: api.number(len(v)) if isinstance(v, Association) else orig(v)


def _extend_normal(orig):
    def g(v):
        if isinstance(v, Association):
            Rule = _script().Rule
            return [Rule((k, x)) for k, x in v.items()]
        return orig(v)
    return g


def _extend_map(orig):
    def g(f, xs, *rest):
        if isinstance(xs, Association) and not rest:
            call = _script()._call
            return xs.map_values(lambda v: call(f, v))
        return orig(f, xs, *rest)
    return g


def true_q(v):
    """trueQ(e) is TrueQ[e]: true only for the value true (an undecided equation is false)."""
    if isinstance(v, bool):
        return v
    if isinstance(v, api.Expr) and v.kind == "call" and v.name in ("true", "false"):
        return v.name == "true"
    s = _script()
    if s._CURRENT is None or not isinstance(v, s.Equation) and not s._is_predicate(v):
        return False
    try:
        return s._CURRENT.truth(v)[0] is True
    except Exception:  # noqa: BLE001 - undecided is not true
        return False


def _through_rules(orig):
    """An algebraic operation on a rule acts on both sides (Simplify[a -> b] is a -> Simplify[b] for atoms a)."""
    def g(e, *rest, **kw):
        Rule = _script().Rule
        if isinstance(e, Rule):
            return Rule((g(e[0], *rest, **kw), g(e[1], *rest, **kw)))
        return orig(e, *rest, **kw)
    return g


_RULE_THREADED = ("simplify", "fullSimplify", "expand", "factor", "together", "cancel", "apart", "collect",
                  "refine", "functionExpand", "powerExpand", "expandNumerator", "trigReduce", "trigExpand")

# ---------------------------------------------------------------- expression size (profiling swell)

_FULLFORM_TOKEN = None


def leaf_count(e) -> int:
    """leafCount(e) is Mathematica's LeafCount: the atoms and heads of the FullForm (1/2 is Rational[1, 2]: 3,
    -x is Times[-1, x]: 3), counted on the FullForm WolfSymb gives for e."""
    global _FULLFORM_TOKEN
    import re
    if _FULLFORM_TOKEN is None:
        _FULLFORM_TOKEN = re.compile(r'"(?:[^"\\]|\\.)*"|[A-Za-z$][A-Za-z0-9$`]*|\d+(?:\.\d*)?(?:`[\d.]*)?(?:\*\^-?\d+)?')
    s = _script()
    if isinstance(e, bool):
        return 1
    if isinstance(e, list):
        return 1 + sum(leaf_count(x) for x in e)
    if isinstance(e, s.Rule):
        return 1 + leaf_count(e[0]) + leaf_count(e[1])
    if isinstance(e, str):
        return 1
    e = s._num(e)
    if isinstance(e, api.Expr):
        return len(_FULLFORM_TOKEN.findall(api.to_mathematica(e, True)))
    return 1


def byte_count(e) -> int:
    """byteCount(e): the bytes of e in WolfSymb's binary form (serialize, shared subexpressions stored once); lists
    and rules add their parts. A size measure for profiling, not Mathematica's ByteCount (which counts its own
    memory layout)."""
    s = _script()
    if isinstance(e, list):
        return 16 + sum(byte_count(x) for x in e)
    if isinstance(e, s.Rule):
        return 16 + byte_count(e[0]) + byte_count(e[1])
    if isinstance(e, str):
        return len(e.encode())
    e = s._num(e)
    if isinstance(e, api.Expr):
        return len(api.serialize(e))
    return 16


def string_length(t) -> int:
    """stringLength(s) is StringLength: the number of characters of a string."""
    if not isinstance(t, str):
        raise UnsupportedDomainError("stringLength: the argument must be a string")
    return len(t)


def expression_size(e):
    """expressionSize(e): <|"LeafCount", "ByteCount", "TextLength" (characters of the InputForm)|>, to watch
    intermediate expression swell inside a session."""
    from .mathematica_bridge import to_mathematica_text
    return association([_script().Rule(("LeafCount", leaf_count(e))), _script().Rule(("ByteCount", byte_count(e))),
                        _script().Rule(("TextLength", len(to_mathematica_text(e))))])


def hermite_decomposition(m):
    """hermiteDecomposition(m) = {U, H}: Hermite normal form H and unimodular U with U.m == H."""
    from . import matrices
    u, h = matrices.hermite_decomposition(m)
    return [u, h]


SCRIPT_FUNCTIONS = {
    "hermiteDecomposition": hermite_decomposition,
    "leafCount": leaf_count, "byteCount": byte_count, "stringLength": string_length, "expressionSize": expression_size,
    "association": association, "lookup": lookup, "keyWrap": KeyWrap, "associationThread": association_thread,
    "keyValueMap": key_value_map, "keyExistsQ": key_exists_q, "keySelect": key_select, "keys": keys,
    "values": values, "associationQ": lambda v: isinstance(v, Association),
    "matrixRankMod": matrix_rank_mod, "nullSpaceMod": null_space_mod, "rowReduceMod": row_reduce_mod,
    "linearSolveMod": linear_solve_mod, "arrayRules": array_rules,
    "bigO": big_o, "headOf": head_of, "seriesCoefficientAt": series_coefficient_at,
    "bernoulliB": bernoulli_b, "coefficientRules": coefficient_rules,
    "replacePart": replace_part, "unitVector": unit_vector, "deleteDuplicatesBy": delete_duplicates_by,
    "extract": extract, "rotateLeft": rotate_left, "rotateRight": rotate_right,
    "findIntegerNullVector": find_integer_null_vector, "trueQ": true_q,
    "takeWhile": take_while, "lengthWhile": length_while, "arrayDepth": array_depth, "arrayQ": array_q,
    "partAt": part_at,
}

# existing builtins extended in place: name -> wrapper factory
_EXTENDED = {"seriesCoefficient": series_coefficient, "part": part, "exponent": exponent, "transpose": transpose,
             "reverse": reverse, "rationalize": rationalize, "toString": to_string, "length": _extend_length,
             "normal": _extend_normal, "map": _extend_map, "mapAt": map_at, "dot": _extend_dot,
             "latticeReduce": _extend_lattice_reduce}
_SERIES_FUNCTIONS = ("exp", "log", "sqrt", "sin", "cos", "sinh", "cosh")


def install(builtins, special, library, not_listable):
    """Register the functions into the script interpreter's tables (called once by wolfsymb.script)."""
    for name, factory in _EXTENDED.items():
        builtins[name] = factory(builtins[name])
        if name in library:
            library[name] = builtins[name]
    for name in _RULE_THREADED:
        if name in builtins:
            builtins[name] = _through_rules(builtins[name])
            if name in library:
                library[name] = builtins[name]
    builtins["outer"] = outer
    if "outer" in library:
        library["outer"] = outer
    for name in _SERIES_FUNCTIONS:
        builtins[name] = _series_fn(name, builtins[name])
    builtins.update(SCRIPT_FUNCTIONS)
    library.update(SCRIPT_FUNCTIONS)
    special["seqLam"] = _sp_seq_lam
    special["timed"] = _sp_timed
    special["setCase"] = _sp_set_case(special["setCase"])
    not_listable.update({"part", "normal", "length", "map", "outer", "hermiteDecomposition"})

"""Exact algebraic numbers: ``root`` objects, minimal polynomials and ``root_reduce`` (core plan C1a).

>>> from wolfsymb import parse, symbol
>>> from wolfsymb.algebraic import root, minimal_polynomial, root_reduce
>>> x = symbol("x")
>>> minimal_polynomial(parse("sqrt(2) + sqrt(3)"), x)
x^4 - 10 * x^2 + 1

``root(p, k)`` is the k-th root (k from 1) of the polynomial p over Q in Mathematica's ``Root`` order: the real
roots in increasing order, then the non-real roots by real part and then imaginary part (so a conjugate pair is
consecutive, the root with negative imaginary part first). A polynomial that is not irreducible is factored and
its distinct roots are counted together.

**Representation.** A root is an ordinary kernel expression, the declared function
``root(k, c0, c1, ..., cn)`` whose arguments are integers: the index k and the coefficients (low to high) of the
minimal polynomial, which is primitive with positive leading coefficient. The form is canonical (equal numbers
have equal expressions), has no free symbols, is hashed and serialised (CBOR) like any other expression, and
sums, products and powers of roots are ordinary kernel expressions. The exact value type is FLINT's ``qqbar``
(``wolfsymb._core.AlgNum``, cpp/algebraic). :func:`to_facet` and :func:`to_mathematica` print the readable forms
``root(x^5 - x + 1, 1)`` and ``Root[#^5-#+1&, 1]``.

**Arithmetic.** ``root_reduce(e)`` converts an expression built from rational numbers, ``I``, rational powers
(radicals), and roots to one exact algebraic number and writes it back as: a rational number (degree 1); a radical
``a + b sqrt(m)`` or ``a + b I sqrt(m)`` (degree 2); otherwise a single ``root`` of the minimal polynomial. Arithmetic
on unreduced expressions stays symbolic, which is cheaper; nothing is reduced implicitly. The degree of a
result is bounded (``degree_limit``, default 512): a larger one raises ``UnsupportedDomainError``.
"""

from __future__ import annotations

from fractions import Fraction

from . import _core, api
from .errors import UnsupportedDomainError, UsageError

AlgNum = _core.AlgNum

__all__ = ["root", "roots", "minimal_polynomial", "root_reduce", "root_n", "is_root", "algebraic_sign",
           "algebraic_compare", "to_algnum", "from_algnum", "to_facet", "to_mathematica", "verify_root",
           "to_cbor", "from_cbor", "SCRIPT_FUNCTIONS"]

_DEGREE_LIMIT = 512


# ------------------------------------------------------------------------------------------------ numbers

def _frac(e) -> Fraction:
    v = e.to_python() if hasattr(e, "to_python") else e
    return Fraction(v)


def _num_alg(e) -> "AlgNum":
    """AlgNum of a number expression (rational or Gaussian rational)."""
    re_, im_ = api.re(e), api.im(e)
    a = AlgNum.rational(str(_frac(re_).numerator), str(_frac(re_).denominator))
    if im_ != 0:
        b = _frac(im_)
        a = a.add(AlgNum.imaginary_unit().mul(AlgNum.rational(str(b.numerator), str(b.denominator))))
    return a


def _head_name(e):
    try:
        return e.head.name
    except Exception:  # noqa: BLE001
        return None


def is_root(e) -> bool:
    """True when e is a ``root(k, c0, ..., cn)`` call."""
    return e.kind == "call" and _head_name(e) == "root" and len(e.args) >= 3 and all(a.kind == "number" for a in e.args)


_ALGNUM_CACHE: dict = {}  # (expression, degree limit) -> AlgNum; AlgNum is immutable
_ENCLOSURE_CACHE: dict = {}  # (expression, digits) -> enclosure tuple


def to_algnum(e, degree_limit: int = _DEGREE_LIMIT) -> "AlgNum":
    """The exact algebraic number of an expression built from rational numbers, I, rational powers, +, *, and
    ``root`` objects; anything else (a symbol, pi, exp(1), ...) raises ``UnsupportedDomainError``."""
    e = api._as_expr(e)
    key = (e, degree_limit)
    hit = _ALGNUM_CACHE.get(key)
    if hit is not None:
        return hit
    memo: dict = {}

    def go(t):
        key = t
        if key in memo:
            return memo[key]
        k = t.kind
        if k == "number":
            r = _num_alg(t)
        elif k == "add":
            r = None
            for a in t.args:
                v = go(a)
                r = v if r is None else r.add(v, degree_limit)
        elif k == "mul":
            r = None
            for a in t.args:
                v = go(a)
                r = v if r is None else r.mul(v, degree_limit)
        elif k == "pow":
            base, ex = t.args
            if ex.kind != "number" or api.im(ex) != 0:
                raise UnsupportedDomainError("the exponent is not a rational number: not an algebraic number")
            q = _frac(ex)
            r = go(base).pow_rational(q.numerator, q.denominator)
        elif is_root(t):
            idx = int(_frac(t.args[0]))
            r = AlgNum.root([str(int(_frac(a))) for a in t.args[1:]], idx)
        else:
            raise UnsupportedDomainError(f"not an algebraic number: {t}")
        memo[key] = r
        return r

    r = go(e)
    if len(_ALGNUM_CACHE) >= 256:
        _ALGNUM_CACHE.pop(next(iter(_ALGNUM_CACHE)))
    _ALGNUM_CACHE[key] = r
    return r


def _sqfree(n: int):
    """(s, m) with n = s^2 m, m squarefree (n != 0), or None when n is too large to factor."""
    sign = -1 if n < 0 else 1
    n = abs(n)
    if n.bit_length() > 180:
        return None
    s, m = 1, 1
    if n > 1:
        for p, e in _core.nt_factor(str(n)):
            p, e = int(p), int(e)
            s *= p ** (e // 2)
            m *= p ** (e % 2)
    return s, sign * m


def from_algnum(a, context=None, degree_two_radicals: bool = True, index=None):
    """An expression for the algebraic number a: a rational number, a radical (degree 2, unless
    ``degree_two_radicals=False``), or the ``root(k, c0, ..., cn)`` object."""
    d = a.degree()
    if d == 1:
        n, den = a.rational_value()
        return api.rational(int(n), int(den), context)
    cs = a.minimal_polynomial()
    if d == 2 and degree_two_radicals:
        c0, b, c2 = (int(v) for v in cs)
        disc = b * b - 4 * c0 * c2
        sf = _sqfree(disc)
        if sf is not None:
            s, m = sf
            den = 2 * c2
            rad = api.sqrt(api.number(abs(m), context))
            if m < 0:
                rad = rad * api.I
            first = api.rational(-b, den, context)
            for sgn in (1, -1):
                cand = first + api.rational(sgn * s, den, context) * rad
                try:
                    if to_algnum(cand).equals(a):
                        return cand
                except UnsupportedDomainError:
                    pass
    head = api.function("root", len(cs) + 1, context)
    return head(api.number(index if index is not None else a.index(), context), *[api.number(int(c), context) for c in cs])


# ------------------------------------------------------------------------------------------------ root

def _poly_coeffs(p, x=None):
    """[Fraction] low to high of a polynomial in one symbol with rational coefficients."""
    if isinstance(p, (list, tuple)):
        return [Fraction(_frac(c) if isinstance(c, _core.Expr) else c) for c in p]
    p = api._as_expr(p)
    free = _core.free_symbols(p)
    if x is None:
        if len(free) != 1:
            raise UsageError("root: the polynomial must have exactly one variable (or pass the variable)")
        x = free[0]
    x = api._as_expr(x)
    try:
        cs = api.coefficients(api.expand(p), x)
        deg = max(cs) if cs else 0
        return [_frac(cs[k]) if k in cs else Fraction(0) for k in range(deg + 1)]
    except (TypeError, ValueError) as err:
        raise UnsupportedDomainError("root: a polynomial with rational coefficients is required") from err


def root(p, k, x=None, context=None):
    """The k-th root (k from 1, Mathematica's Root order) of the polynomial p with rational coefficients, as an
    expression: a rational number for a linear factor, otherwise ``root(k, c0, ..., cn)`` of its minimal polynomial.
    ``p`` is an expression in one variable (``x`` names it when p has several symbols) or a coefficient list
    (low to high).

    >>> from wolfsymb import symbol
    >>> x = symbol("x")
    >>> to_mathematica(root(x**5 - x + 1, 1))
    'Root[#^5-#+1&, 1]'"""
    cs = _poly_coeffs(p, x)
    a = AlgNum.rational_poly_root([(str(c.numerator), str(c.denominator)) for c in cs], int(k))
    out = from_algnum(a, context, degree_two_radicals=False)
    if len(_ALGNUM_CACHE) >= 256:
        _ALGNUM_CACHE.pop(next(iter(_ALGNUM_CACHE)))
    _ALGNUM_CACHE[(out, _DEGREE_LIMIT)] = a  # the number is already exact here: to_algnum(out) needs no rebuild
    return out


def minimal_polynomial(expr, x):
    """The minimal polynomial over Q (primitive integer coefficients, positive leading coefficient) of the algebraic
    number ``expr`` (radicals, I and roots), as a polynomial in x. A rational number r = p/q gives ``q x - p``.

    >>> from wolfsymb import parse, symbol
    >>> minimal_polynomial(parse("sqrt(2) + sqrt(3)"), symbol("x"))
    x^4 - 10 * x^2 + 1"""
    x = api._as_expr(x)
    cs = to_algnum(expr).minimal_polynomial()
    out = api.number(0, x.context)
    for k, c in enumerate(cs):
        out = out + api.number(int(c), x.context) * x ** k
    return out


def root_reduce(expr, degree_limit: int = _DEGREE_LIMIT):
    """``expr`` with every maximal algebraic subexpression replaced by a single exact number: a rational, a radical
    of degree 2, or one ``root`` of its minimal polynomial. Expressions with symbols are reduced inside.

    >>> from wolfsymb import parse
    >>> root_reduce(parse("sqrt(2) + sqrt(3) - sqrt(3)"))
    sqrt(2)"""
    expr = api._as_expr(expr)

    def go(t):
        try:
            return from_algnum(to_algnum(t, degree_limit), t.context)
        except UnsupportedDomainError:
            pass
        if t.kind in ("add", "mul"):
            # the algebraic terms (factors) are combined into one number, the rest is reduced inside
            acc, rest = None, []
            for a in t.args:
                try:
                    v = to_algnum(a, degree_limit)
                except UnsupportedDomainError:
                    rest.append(go(a))
                    continue
                if acc is None:
                    acc = v
                else:
                    try:
                        acc = acc.add(v, degree_limit) if t.kind == "add" else acc.mul(v, degree_limit)
                    except UnsupportedDomainError:
                        rest.append(from_algnum(v, t.context))
            parts = ([from_algnum(acc, t.context)] if acc is not None else []) + rest
            out = parts[0]
            for a in parts[1:]:
                out = out + a if t.kind == "add" else out * a
            return out
        if t.kind == "pow":
            return go(t.args[0]) ** go(t.args[1])
        if t.kind == "call":
            return t.head(*[go(a) for a in t.args])
        return t

    return go(expr)


def algebraic_sign(expr) -> int:
    """-1, 0 or 1: the sign of a real algebraic number, exactly."""
    return to_algnum(expr).sign()


def algebraic_compare(a, b) -> int:
    """-1, 0 or 1: the order of two real algebraic numbers, exactly."""
    return to_algnum(a).compare_real(to_algnum(b))


def root_n(expr, digits: int = 20):
    """A certified numerical enclosure (a Ball) of an algebraic number with ``digits`` digits."""
    expr = api._as_expr(expr)
    key = (expr, _int(digits))
    enc = _ENCLOSURE_CACHE.get(key)
    if enc is None:
        enc = to_algnum(expr).enclosure(key[1])
        if len(_ENCLOSURE_CACHE) >= 64:
            _ENCLOSURE_CACHE.pop(next(iter(_ENCLOSURE_CACHE)))
        _ENCLOSURE_CACHE[key] = enc
    re_, im_, re_d, im_d, rad, certified = enc
    return api.Ball(re_, im_, rad, re_d, im_d, certified)


def verify_root(poly, r) -> bool:
    """True when the algebraic number r is exactly a root of poly (substitution in the field Q(r))."""
    cs = _poly_coeffs(poly)
    return to_algnum(r).evaluate_rational_poly([(str(c.numerator), str(c.denominator)) for c in cs]).is_zero()


def to_cbor(r) -> bytes:
    """CBOR bytes of an algebraic number (a root object or an expression that is one)."""
    return to_algnum(r).to_cbor()


def from_cbor(data: bytes, context=None):
    """The root expression from :func:`to_cbor` bytes."""
    return from_algnum(AlgNum.from_cbor(data), context, degree_two_radicals=False)


# ------------------------------------------------------------------------------------------------ printers

def to_facet(expr) -> str:
    """FacetIR text with each root shown as ``root(x^5 - x + 1, 1)``: the same text as ``str(expr)``.

    The polynomial variable is ``x``, or the first of ``y, z, t, u, v, w, x1, x2, ...`` that is not a symbol of the
    printed expression, so a root never reads as depending on the user's own ``x``."""
    return str(api._as_expr(expr))


def to_mathematica(expr) -> str:
    """Mathematica text with each root shown as ``Root[#^5-#+1&, 1]`` (the same as ``api.to_mathematica``)."""
    return api.to_mathematica(api._as_expr(expr))


def canonical_roots(expr):
    """Replace each parsed ``root(poly, k)`` (a polynomial in one symbol, integer k) by the canonical object
    ``root(k, c0, ..., cn)``, so that ``parse(str(e)) == e``. Other calls (including ``root`` with other shapes or a
    polynomial that is not over Q) are left unchanged."""
    expr = api._as_expr(expr)
    if "root" not in _core.function_names(expr):
        return expr
    found: dict = {}

    def walk(t):
        if t.kind in ("number", "symbol", "constant"):
            return
        if _head_name(t) == "root" and len(t.args) == 2 and t.args[1].kind == "number":
            found[t] = None
        for a in t.args:
            walk(a)

    walk(expr)
    for call in found:
        try:
            expr = api.replace(expr, call, root(call.args[0], _int(call.args[1])))
        except Exception:  # noqa: BLE001 - not a polynomial over Q in one symbol: keep the call as written
            pass
    return expr


# ------------------------------------------------------------------------------------------------ radicals

def _fr(q: Fraction):
    return api.rational(q.numerator, q.denominator)


def _cardano(a0: Fraction, a1: Fraction, a2: Fraction):
    """Three expressions for the roots of x^3 + a2 x^2 + a1 x + a0 (Cardano)."""
    from .solve import _sqrt
    b, c, d = a2, a1, a0
    p = c - b * b / 3
    q = 2 * b ** 3 / 27 - b * c / 3 + d
    s = b / 3
    if p == 0:
        w = _fr(-q)
    else:
        disc = q * q / 4 + p ** 3 / 27
        w = _fr(-q / 2) + _sqrt(_fr(disc))
    u = w ** api.rational(1, 3)
    v = _fr(-p / 3) / u
    r3 = api.sqrt(api.number(3))
    om = [api.number(1), api.rational(-1, 2) + api.rational(1, 2) * api.I * r3,
          api.rational(-1, 2) - api.rational(1, 2) * api.I * r3]
    return [om[k] * u + om[(3 - k) % 3] * v - _fr(s) for k in range(3)]


def _ferrari(a0: Fraction, a1: Fraction, a2: Fraction, a3: Fraction, cubic=None):
    """Four expressions for the roots of x^4 + a3 x^3 + a2 x^2 + a1 x + a0 (Ferrari)."""
    from .solve import _sqrt
    a, b, c, d = a3, a2, a1, a0
    p = b - 3 * a * a / 8
    q = c - a * b / 2 + a ** 3 / 8
    r = d - a * c / 4 + a * a * b / 16 - 3 * a ** 4 / 256
    s = _fr(a / 4)
    out = []
    if q == 0:
        sd = _sqrt(_fr(p * p - 4 * r))
        for sg in (1, -1):
            z = (_fr(-p) + sg * sd) / 2
            for t in (1, -1):
                out.append(t * api.sqrt(z) - s)
        return out
    m = (cubic or _cardano)(-q * q / 8, p * p / 4 - r, p)[0]
    S = api.sqrt(2 * m)
    for eps in (1, -1):
        dd = -(_fr(2 * p) + 2 * m + eps * S * _fr(q) / m)
        for t in (1, -1):
            out.append((eps * S + t * api.sqrt(dd)) / 2 - s)
    return out


def _radical_roots(cs, budget: int = 700):
    """{root index (1-based): expression} for the roots of the monic rational polynomial with coefficient list cs
    (degree 3 or 4) found by Cardano/Ferrari and checked exactly; roots without a short verified formula are
    left out."""
    d = len(cs) - 1
    lead = cs[-1]
    mon = [c / lead for c in cs]
    try:
        cands = _cardano(*mon[:3]) if d == 3 else _ferrari(*mon[:4])
    except Exception:  # noqa: BLE001 - any failure of the formula: fall back to root objects
        return {}
    pol = [(str(c.numerator), str(c.denominator)) for c in cs]
    ints = _clear(cs)
    refs = [AlgNum.root(ints, k) for k in range(1, d + 1)]
    out = {}
    for cand in cands:
        if api.leaf_count(cand) > budget:
            continue
        try:
            v = to_algnum(cand)
        except UnsupportedDomainError:
            continue
        for k, rf in enumerate(refs):
            if rf.equals(v) and (k + 1) not in out:
                out[k + 1] = cand
                break
    del pol
    return out


def _clear(cs):
    from math import lcm
    den = 1
    for c in cs:
        den = lcm(den, c.denominator)
    return [str(int(c * den)) for c in cs]


# ------------------------------------------------------------------------------------------------ roots

def roots(p, x=None, radicals: bool = True, context=None):
    """[(root, multiplicity)] of the polynomial p (rational coefficients) in x, in root order, all exact.

    Factors of degree 1 give rationals, degree 2 radicals, degree 3 and 4 give Cardano/Ferrari radicals (checked
    exactly; a formula over 700 leaves is replaced by the root object) unless ``radicals=False``, and every other
    irreducible factor gives ``root`` objects.

    >>> from wolfsymb import symbol
    >>> x = symbol("x")
    >>> [to_facet(r) for r, m in roots(x**5 - x + 1, x)][0]
    'root(x^5 - x + 1, 1)'"""
    cs = _poly_coeffs(p, x)
    while cs and cs[-1] == 0:
        cs.pop()
    if len(cs) < 2:
        raise UnsupportedDomainError("roots: the polynomial must be nonconstant")
    ints = _clear(cs)
    allroots = []  # (AlgNum, multiplicity)
    from .api import factor
    x_ = api.symbol("wsRootsVar")
    pe = api.number(0)
    for k, c in enumerate(cs):
        pe = pe + _fr(c) * x_ ** k
    fac = factor(pe)
    parts = list(fac.args) if fac.kind == "mul" else [fac]
    for part in parts:
        base, mult = part, 1
        if part.kind == "pow" and part.args[1].kind == "number":
            base, mult = part.args[0], int(_frac(part.args[1]))
        if x_ not in _core.free_symbols(base):
            continue
        fcs = _poly_coeffs(base, x_)
        ints_f = _clear(fcs)
        # one call per irreducible factor: its roots in root order (the position is the index k)
        for k, a in enumerate(AlgNum.all_roots(ints_f), 1):
            allroots.append((a, mult, fcs, k))
    import functools
    if len(parts) > 1:
        allroots.sort(key=functools.cmp_to_key(lambda u, v: u[0].compare_root_order(v[0])))
    out = []
    cache: dict = {}
    for a, mult, fcs, k in allroots:
        deg = a.degree()
        e = None
        if radicals and deg in (3, 4):
            key = tuple(fcs)
            if key not in cache:
                cache[key] = _radical_roots(fcs)
            e = cache[key].get(k)
        if e is None:
            e = from_algnum(a, context, degree_two_radicals=True, index=k)
        out.append((e, mult))
    return out


# ------------------------------------------------------------------------------------------------ solve bridge

def algebraic_number_to_expr(an, radicals: bool = True, context=None):
    """The expression for a :class:`wolfsymb.AlgebraicNumber` h(theta) (what the polynomial solver returns for an
    irreducible factor of degree >= 3): a root object (or radicals for degree 3-4 with ``radicals=True``)."""
    f = [_num_alg(c) if c.kind == "number" else to_algnum(c) for c in an.f]
    h = [to_algnum(c) for c in an.h]
    real = all(a.is_rational() for a in f)
    if real:
        fq = [Fraction(*(int(v) for v in a.rational_value())) for a in f]
        ints = _clear(fq)
        theta = AlgNum.root(ints, an.index + 1)
        trivial = len(an.h) == 2 and h[0].is_zero() and h[1].equals(AlgNum.integer(1))
        if trivial and radicals and len(fq) - 1 in (3, 4):
            e = _radical_roots(fq).get(an.index + 1)
            if e is not None:
                return e
    else:
        d = len(f) - 1
        # roots of f over Q(i): the roots of f * conj(f) (rational) at which f vanishes, in root order
        fc = [(Fraction(*(int(v) for v in a.re().rational_value())), Fraction(*(int(v) for v in a.im().rational_value())))
              for a in f]
        g = [Fraction(0)] * (2 * d + 1)
        for i, (ar, ai) in enumerate(fc):
            for j, (br, bi) in enumerate(fc):
                g[i + j] += ar * br + ai * bi
        cand = []
        gi = _clear(g)
        k = 1
        while True:
            try:
                r = AlgNum.root(gi, k)
            except UnsupportedDomainError:
                break
            acc = AlgNum.integer(0)
            for c in reversed(f):
                acc = acc.mul(r).add(c)
            if acc.is_zero():
                cand.append(r)
            k += 1
        if an.index >= len(cand):
            raise UnsupportedDomainError("solve: could not identify the root of a factor over Q(i)")
        theta = cand[an.index]
    val = AlgNum.integer(0)
    for c in reversed(h):
        val = val.mul(theta).add(c)
    return from_algnum(val, context)


# ------------------------------------------------------------------------------------------------ factor options

def factor_args(extra):
    """(positional, keyword) arguments for ``api.factor`` from the extra arguments of a script call
    ``factor(e, ...)``: Mathematica's ``GaussianIntegers -> True`` is the Gaussian factorisation; ``Extension -> ...``
    (factoring over a number field, core plan C1c) is passed on as ``extension=``."""
    pos, kw = [], {}
    for a in extra:
        if isinstance(a, tuple) and len(a) == 2:
            key = str(a[0]).replace("_", "").lower()
            val = str(a[1]).lower()
            if key == "gaussianintegers":
                kw["gaussian"] = val in ("true", "1")
                continue
            if key == "extension":
                if val in ("none", "0"):
                    continue
                kw["extension"] = a[1]
                continue
            if key == "modulus":
                kw["modulus"] = int(str(a[1]))
                continue
            raise UnsupportedDomainError(f"factor: unsupported option {a[0]}")
        pos.append(a)
    return pos, kw


# ------------------------------------------------------------------------------------------------ script

def _int(v):
    return int(_frac(v)) if isinstance(v, _core.Expr) else int(v)


def _falsy(v) -> bool:
    return str(v).lower() in ("false", "0", "no")


def _s_root(*args):
    """root(poly, k) (poly in one variable), or the printed canonical form root(k, c0, ..., cn)."""
    if len(args) == 2:
        return root(args[0], _int(args[1]))
    if len(args) >= 3 and all(isinstance(a, _core.Expr) and a.kind == "number" for a in args):
        return root([_frac(c) for c in args[1:]], _int(args[0]))
    raise UsageError("root(poly, k) or root(k, c0, c1, ..., cn)")


def _s_roots(p, x, *opts):
    radicals = True
    for o in opts:
        if isinstance(o, tuple) and len(o) == 2 and str(o[0]).lower() == "radicals":
            radicals = not _falsy(o[1])
    return [r for r, _m in roots(p, x, radicals=radicals)]


SCRIPT_FUNCTIONS = {
    "root": _s_root,
    "roots": _s_roots,
    "minimalPolynomial": minimal_polynomial,
    "rootReduce": lambda e: root_reduce(e),
}

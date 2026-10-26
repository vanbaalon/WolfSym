"""Indefinite integrals R(x)/sqrt(P), deg P >= 5 (genus >= 2): Hermite reduction in the hyperelliptic function field.

For y^2 = P(x), P squarefree of degree d, genus g = (d - 1) // 2, every R(x) dx / y is written as

    R dx / y = d(G y) + sum_{i < d - 1} b_i x^i dx / y + sum_j A_j(x) / q_j(x) dx / y,

G rational in x with denominators prime to nothing but the poles of R (at most one order lower than R's), x^i dx / y
the standard basis of H^1 (i < g: holomorphic, g <= i < 2g: second kind at infinity; d even adds the third-kind
class i = 2g with residues at the two points at infinity) and the last sum the simple poles at the roots of the
irreducible factors q_j of the denominator that are prime to P. The reduction is exact linear algebra over
Q(parameters) (one unknown per coefficient; the identity is checked symbolically), so the algebraic part
G y is always a correct closed form; the remaining classes are returned as unevaluated definite integrals
`integral(f_i(t), t, x0, x)` from a regular base point x0 of the sample region (a certified numerical value:
`numeric_value`, which uses the certified quadrature of `wolfsymb.integration`). When no class is left the integral is
elementary-algebraic; when the third-kind remainder is a logarithmic differential d log(A + B y) of a Pell-Abel unit
(A^2 - B^2 P constant, found by the continued fraction of y in Q((1/x))) the logarithm is returned.
"""

from __future__ import annotations

from fractions import Fraction

from . import api
from .elliptic import _NotElliptic, _value

__all__ = ["reduce", "numeric_value"]


def genus(s, x):
    return (api.degree(api.expand(s), x) - 1) // 2


def reduce(R, s, x):
    """(G, B, extras): R / sqrt(s) = d(G sqrt(s)) + sum_i B[i] x^i / sqrt(s) + sum_j A_j / q_j / sqrt(s), the
    q_j the irreducible factors of the denominator of R prime to s (extras = [(q_j, A_j)]). Over Q(parameters)."""
    from .algebra import solve_linear
    h = api.degree(api.expand(s), x)
    num, den = api.numerator(R), api.denominator(R)
    poles = []                                         # (q, multiplicity, divides s)
    if x in api.free_symbols(den):
        t = api.factor(den)
        for g in (t.args if t.kind == "mul" else [t]):
            m = 1
            if g.kind == "pow" and g.args[1].is_number():
                g, m = g.args[0], int(g.args[1].to_python())
            if x not in api.free_symbols(g):
                continue
            divides = x not in api.free_symbols(api.denominator(api.cancel(s / g)))
            poles.append((g, m, divides))
    dn = api.degree(api.expand(num), x) - api.degree(api.expand(den), x)
    unknowns = []

    def fresh():
        u = api.symbol(f"wsHyp{len(unknowns) + 1}")
        unknowns.append(u)
        return u

    Dg = api._as_expr(1)
    for g, m, divides in poles:
        Dg = Dg * g ** (m if divides else m - 1)
    degD = api.degree(api.expand(Dg), x) if x in api.free_symbols(Dg) else 0
    P = api._as_expr(0)
    for k in range(0, degD + max(0, dn - h + 2)):
        P = P + fresh() * x ** k
    G = P / Dg
    basis = {i: fresh() for i in range(h - 1)}
    Bx = sum((u * x ** i for i, u in basis.items()), api._as_expr(0))
    extra = {}
    for g, m, divides in poles:
        if not divides:
            dq = api.degree(api.expand(g), x)
            A = sum((fresh() * x ** k for k in range(dq)), api._as_expr(0))
            extra[g] = A
            Bx = Bx + A / g
    eq = api.together(R - (api.diff(G, x) * s + G * api.diff(s, x) / 2) - Bx)
    co = api.coefficients(api.expand(api.numerator(eq)), x)
    sol = solve_linear(list(co.values()), unknowns)
    if not sol.consistent or sol.free:
        raise _NotElliptic()
    B = {i: api.cancel(sol[u]) for i, u in basis.items()}
    B = {i: v for i, v in B.items() if v != 0}
    extras = []
    for g, A in extra.items():
        a = api.cancel(api.substitute(A, dict(sol)))
        if a != 0:
            extras.append((g, a))
    return api.cancel(api.substitute(G, dict(sol))), B, extras


def _reduced_form(R, s, x):
    """The canonical class of R dx / sqrt(s): (B, extras) (G dropped); None when the reduction fails."""
    try:
        G, B, extras = reduce(R, s, x)
    except _NotElliptic:
        return None
    return B, extras


# ---------------------------------------------------------------- Pell-Abel units (logarithmic parts)

def _pell_unit(s, x, tries=6):
    """Polynomials A, B over Q (s monic times a rational square lead, even degree) with A^2 - B^2 s = c constant, from
    the continued fraction of sqrt(s) in Q((1/x)); the fundamental unit and its powers up to `tries` terms, as
    [(A, B, c)]. [] when the expansion does not become periodic within the bound (no unit in that range)."""
    try:
        co = api.coefficients(api.expand(s), x)
    except Exception:  # noqa: BLE001
        return []
    d = max(co)
    if d % 2 or any(not (v.is_number() and _rat(v) is not None) for v in co.values()):
        return []
    lead = _rat(co[d])
    r = _isqrt_rat(lead)
    if r is None:
        return []
    p = [_rat(co.get(k, api._as_expr(0))) for k in range(d + 1)]      # ascending
    # sqrt(s) = r x^g (1 + ...) = polynomial part a0 + O(1/x); continued fraction with complete quotients
    # (P_k + sqrt(s)) / Q_k, all polynomial arithmetic over Q: Q_{k+1} = (s - P_{k+1}^2) / Q_k
    half = d // 2
    sq = _poly_sqrt_floor(p, half, r)
    a0 = sq
    Pk, Qk = a0, [Fraction(1)]
    a_prev, b_prev = [Fraction(1)], [Fraction(0)]
    a_cur, b_cur = a0[:], [Fraction(1)]
    out = []
    for step in range(1, 4 * d + 12):
        num = _padd(_pmul(p, [Fraction(1)]), _pneg(_pmul(Pk, Pk)))            # s - P_k^2
        Qn = _pdiv_exact(num, Qk)
        if Qn is None:
            return out
        # a_k = floor((P_k + sqrt(s)) / Q_k) = floor((P_k + a0) / Q_k) (polynomial part)
        ak = _pdivmod(_padd(Pk, a0), Qn)[0]
        Pn = _padd(_pmul(ak, Qn), _pneg(Pk))
        a_next = _padd(_pmul(ak, a_cur), a_prev)
        b_next = _padd(_pmul(ak, b_cur), b_prev)
        a_prev, b_prev, a_cur, b_cur = a_cur, b_cur, a_next, b_next
        Pk, Qk = Pn, Qn
        if len(Qk) == 1 and Qk[0] != 0:
            # A^2 - B^2 s = (-1)^k Q_k: a_cur^2 - s b_cur^2 is the constant Q (a0, b0 = the previous convergent)
            Ac, Bc = a_prev, b_prev
            c = _padd(_pmul(Ac, Ac), _pneg(_pmul(p, _pmul(Bc, Bc))))
            if len(c) == 1 and c[0] != 0:
                out.append((Ac, Bc, c[0]))
                if len(out) >= 1:
                    return out
    return out


def _rat(v):
    try:
        z = v.to_python()
    except Exception:  # noqa: BLE001
        return None
    if isinstance(z, (int, Fraction)):
        return Fraction(z)
    return None


def _isqrt_rat(q):
    from math import isqrt
    if q <= 0:
        return None
    n, d = q.numerator, q.denominator
    a, b = isqrt(n), isqrt(d)
    return Fraction(a, b) if a * a == n and b * b == d else None


def _ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def _padd(a, b):
    n = max(len(a), len(b))
    return _ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def _pneg(a):
    return [-c for c in a]


def _pmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                out[i + j] += u * v
    return _ptrim(out)


def _pdivmod(a, b):
    a = _ptrim(a)
    b = _ptrim(b)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    r = list(a)
    while len(r) >= len(b) and any(r):
        k = len(r) - len(b)
        c = r[-1] / b[-1]
        q[k] = c
        for i, v in enumerate(b):
            r[i + k] -= c * v
        r = _ptrim(r)
        if len(r) < len(b) or (len(r) == 1 and r[0] == 0):
            break
    return _ptrim(q), _ptrim(r)


def _pdiv_exact(a, b):
    q, r = _pdivmod(a, b)
    return q if len(r) == 1 and r[0] == 0 else None


def _poly_sqrt_floor(p, half, r):
    """The polynomial part (degree half) of sqrt(s) = r x^half sqrt(1 + ...) as a power series in 1/x."""
    d = 2 * half
    # c[k]: coefficients of s / lead descending; solve (sum a_k x^k)^2 = s up to x^{half-1}
    a = [Fraction(0)] * (half + 1)
    a[half] = r
    for k in range(half - 1, -1, -1):
        # coefficient of x^{half + k} in a^2 equals p[half + k]
        acc = Fraction(0)
        for i in range(k + 1, half + 1):
            j = half + k - i
            if k < j <= half:
                acc += a[i] * a[j]
        a[k] = (p[half + k] - acc) / (2 * r)
    return _ptrim(a)


# ---------------------------------------------------------------- the antiderivative

def antiderivative(R, s, const, x, sample, base=None):
    """const * int R(x)/sqrt(s) dx for deg s >= 5 (s squarefree, oriented positive at the sample): the Hermite
    reduction. Elementary-algebraic -> const G sqrt(s); else const (G sqrt(s) + log part + sum b_i integral(t^i/sqrt(s),
    t, x0, x) + ...) with x0 the sample point (a base point in the region). Checked by differentiation of the
    reduced parts. None when the reduction does not apply."""
    zero = api._as_expr(0)
    try:
        G, B, extras = reduce(R, s, x)
    except _NotElliptic:
        return None
    ys = api.sqrt(s)
    # the reduction identity (exactness of the closed part)
    rest = sum((b * x ** i for i, b in B.items()), zero)
    for q, A in extras:
        rest = rest + A / q
    chk = api.together(R - (api.diff(G, x) * s + G * api.diff(s, x) / 2) - rest)
    if api.cancel(chk) != 0:
        return None
    out = G * ys
    if not B and not extras:
        return const * out
    x0 = base if base is not None else sample.get(x)
    if x0 is None:
        return None
    taken = {str(v) for v in api.free_symbols(R) | api.free_symbols(s) | set(sample)}
    t = api.symbol(next((n for n in ("t", "u", "v", "w", "z") if n not in taken), "wsHypT"))
    st = api.substitute(s, {x: t})
    log_part, B, extras = _logarithmic_part(B, extras, s, x)
    out = out + log_part
    node = api.function("integral", 4)
    for i, b in sorted(B.items()):
        out = out + b * node(t ** i / api.sqrt(st), t, x0, x)
    for q, A in extras:
        out = out + node(api.substitute(A / q, {x: t}) / api.sqrt(st), t, x0, x)
    return const * out


def _logarithmic_part(B, extras, s, x):
    """The part of the class (B, extras) that is c d log(A + B y) of a Pell-Abel unit, as (log term, B', extras');
    (0, B, extras) when no multiple of a unit's logarithmic differential is found."""
    zero = api._as_expr(0)
    if extras or not B:
        return zero, B, extras
    h = api.degree(api.expand(s), x)
    if h % 2:
        return zero, B, extras
    try:
        units = _pell_unit(s, x)
    except Exception:  # noqa: BLE001
        units = []
    for Ac, Bc, c in units:
        Ae = sum((api.rational(v.numerator, v.denominator) * x ** k for k, v in enumerate(Ac)), zero)
        Be = sum((api.rational(v.numerator, v.denominator) * x ** k for k, v in enumerate(Bc)), zero)
        # d log(A + B y) = A' / (B y) dx: A'/B is a polynomial
        Q = api.cancel(api.diff(Ae, x) / Be)
        if api.denominator(Q) != 1 and x in api.free_symbols(api.denominator(Q)):
            continue
        cls = _reduced_form(Q, s, x)
        if cls is None or cls[1]:
            continue
        QB = cls[0]
        if not QB:
            continue
        # the unit's class QB: subtract the multiple kappa that leaves the fewest basis integrals
        best = None
        for key in QB:
            kappa = api.cancel(B.get(key, zero) / QB[key])
            if kappa == 0:
                continue
            rest = {i: api.cancel(B.get(i, zero) - kappa * QB.get(i, zero)) for i in set(B) | set(QB)}
            rest = {i: v for i, v in rest.items() if v != 0}
            if len(rest) < len(B) and (best is None or len(rest) < len(best[1])):
                best = (kappa, rest)
        if best is not None:
            return best[0] * api.log(Ae + Be * api.sqrt(s)), best[1], extras
    return zero, B, extras


def numeric_value(F, x, point, digits=20, params=None):
    """(value, radius): F (an antiderivative from `antiderivative`, with `integral(f, t, x0, x)` nodes) at the real
    point, as a complex number and a rigorous bound of its error. Each node is a certified quadrature
    (`wolfsymb.integration.integrate_numeric`), replaced by its midpoint (an exact decimal); the rest is evaluated
    with Arb and the quadrature radii are carried through the coefficients."""
    from .calculus import _walk
    from .integration import integrate_numeric
    sub = dict(params or {})
    sub[x] = point
    nodes = []

    def visit(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name == "integral" and len(n.args) == 4:
            f, t, a, b = n.args
            ball = integrate_numeric(f, t, a, b, digits + 5)
            sym = api.symbol(f"wsHypNode{len(nodes)}")
            nodes.append((sym, ball))
            return sym
        return n
    G = _walk(api.substitute(F, sub), visit, {})
    exact = {}
    for sym, ball in nodes:
        re, im = Fraction(ball.real), Fraction(ball.imag or "0")
        exact[sym] = api.rational(re.numerator, re.denominator) + api.I * api.rational(im.numerator, im.denominator)
    val = complex(api.evaluate(api.substitute(G, exact), backend="arb", digits=digits + 5))
    rad = 0.0
    for sym, ball in nodes:
        c = complex(api.evaluate(api.substitute(api.diff(G, sym), {s: exact[s] for s in exact}), backend="arb",
                                 digits=15))
        rad += abs(c) * float(ball.radius)
    return val, rad

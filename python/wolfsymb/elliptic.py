"""Elliptic integrals in Carlson's symmetric forms, and Gradshteyn–Ryzhik's conventions (integration plan P1).

WolfSymb follows Mathematica: ellipticF(phi, m), ellipticE(phi, m) and ellipticPi(n, phi, m) take the
parameter m = k^2. Gradshteyn–Ryzhik (8.111) write the modulus k: F(phi, k), E(phi, k), Pi(phi, n, k), with
the same sign of the characteristic n as Mathematica. The helpers in ``GR`` convert once.
"""

from __future__ import annotations

from . import api
from ._core import Expr

__all__ = ["to_carlson", "GR"]


def _carlson_incomplete(name, args):
    # For |Re phi| <= pi/2, with s = sin phi, c = cos phi, d = 1 - m s^2 (DLMF 19.25.5, 19.25.9, 19.25.14):
    # F = s R_F(c^2, d, 1), E = F - (m/3) s^3 R_D(c^2, d, 1), Pi = F + (n/3) s^3 R_J(c^2, d, 1, 1 - n s^2).
    n = args[0] if len(args) == 3 else None
    phi, m = args[-2], args[-1]
    s, c = api.sin(phi), api.cos(phi)
    d = 1 - m * s ** 2
    f = s * api.carlsonRF(c ** 2, d, 1)
    if name == "ellipticF":
        return f
    if name == "ellipticE":
        return f - m / 3 * s ** 3 * api.carlsonRD(c ** 2, d, 1)
    return f + n / 3 * s ** 3 * api.carlsonRJ(c ** 2, d, 1, 1 - n * s ** 2)


def _carlson(e: Expr, args) -> Expr:
    name = e.name
    if name == "ellipticK" and len(args) == 1:
        return api.carlsonRF(0, 1 - args[0], 1)
    if name == "ellipticE" and len(args) == 1:
        m = args[0]
        return api.carlsonRF(0, 1 - m, 1) - m / 3 * api.carlsonRD(0, 1 - m, 1)
    if name == "ellipticPi" and len(args) == 2:
        n, m = args
        return api.carlsonRF(0, 1 - m, 1) + n / 3 * api.carlsonRJ(0, 1 - m, 1, 1 - n)
    if name in ("ellipticF", "ellipticE", "ellipticPi") and len(args) >= 2:
        phi = args[-2]
        half_pi = api.pi / 2
        if phi.is_number():
            # the amplitude reduced to |Re phi| <= pi/2: F(phi + j pi) = F(phi) + 2 j K (likewise E, Pi)
            j = round(float(api.evaluate(api.re(phi) / api.pi, backend="arb", digits=20).real))
            if j:
                inner = args[:-2] + [phi - j * api.pi, args[-1]]
                complete = args[:1] + [args[-1]] if name == "ellipticPi" else [args[-1]]
                k = {"ellipticF": api.ellipticK, "ellipticE": api.ellipticE, "ellipticPi": api.ellipticPi}[name]
                return _carlson_incomplete(name, inner) + 2 * j * _carlson(k(*complete), complete)
            return _carlson_incomplete(name, args)
        return api.piecewise([(_carlson_incomplete(name, args), api.le(api.modulus(api.re(phi)), half_pi))],
                             default=api.rebuild(e, args))
    return api.rebuild(e, args) if args else e


def to_carlson(expr) -> Expr:
    """``expr`` with the Legendre integrals K, E, Pi and F, E, Pi (incomplete) written in R_F, R_D and R_J.
    For a symbolic amplitude the form holds for |Re phi| <= pi/2 (a piecewise keeps the original outside);
    a numerical amplitude is first reduced by the quasi-periodicity."""
    from .calculus import _walk
    return _walk(api._as_expr(expr), lambda e, new: _carlson(e, new) if e.kind == "call" else
                 (api.rebuild(e, new) if new else e), {})


class GR:
    """Gradshteyn–Ryzhik's elliptic integrals (8.111, modulus k) as WolfSymb expressions (parameter k^2)."""

    @staticmethod
    def F(phi, k):
        return api.ellipticF(phi, api._as_expr(k) ** 2)

    @staticmethod
    def E(phi, k):
        return api.ellipticE(phi, api._as_expr(k) ** 2)

    @staticmethod
    def Pi(phi, n, k):
        """Pi(phi, n, k) = int_0^phi da / ((1 - n sin^2 a) sqrt(1 - k^2 sin^2 a)) (8.111.4)."""
        return api.ellipticPi(n, phi, api._as_expr(k) ** 2)

    @staticmethod
    def K(k):
        return api.ellipticK(api._as_expr(k) ** 2)

    @staticmethod
    def Ec(k):
        """The complete integral of the second kind, G&R's E(k) (written Ec here: E is the incomplete one)."""
        return api.ellipticE(api._as_expr(k) ** 2)

    @staticmethod
    def D(phi, k):
        """D(phi, k) = (F(phi, k) - E(phi, k)) / k^2 (8.111.5)."""
        k = api._as_expr(k)
        return (GR.F(phi, k) - GR.E(phi, k)) / k ** 2


# ---------------------------------------------------------------- definite integrals by Carlson's reduction
#
# int_lo^hi R(x) / sqrt(s(x)) dx with s a product of h = 3 or 4 real linear factors a_i + b_i x, each positive
# on (lo, hi) (oriented at a sample point of the parameters). R(x)/sqrt(s) is reduced to
#     d/dx (G(x) sqrt(s)) + (alpha0 + alpha1 x [+ alpha2 / (x - c_delta)]) / sqrt(s) + sum_c beta_c / ((x - c) sqrt(s))
# by an ansatz solved as a linear system; the basic integrals are Carlson's (DLMF 19.29.4, 19.29.7, 19.29.8,
# 19.29.15), with the fifth factor of 19.29.8 the constant 1 for int x dx / sqrt(quartic).


class _NotElliptic(Exception):
    pass


def _value(e, sample):
    v = api.evaluate(api.substitute(e, sample) if sample else e, backend="arb", digits=20)
    return complex(v)


def _half_integer(q):
    return q.is_number() and (2 * q).is_number() and api.denominator(q) == 2


def _split(f, x):
    """f = R(x) * prod base_j^(-1/2): R (rational in x) and the bases (polynomials in x), or _NotElliptic."""
    R, bases = api._as_expr(1), []
    for g in (f.args if f.kind == "mul" else [f]):
        if g.kind == "pow" and _half_integer(g.args[1]) and x in api.free_symbols(g.args[0]):
            base, q = g.args
            k = q + api.rational(1, 2)                  # base^q = base^k / sqrt(base), k an integer
            bases.append(base)
            R = R * base ** k
        elif x in api.free_symbols(g) and not _rational_in(g, x):
            raise _NotElliptic()
        else:
            R = R * g
    if not bases:
        raise _NotElliptic()
    return R, bases


def _rational_in(e, x):
    if x not in api.free_symbols(e):
        return True
    if e.kind == "symbol":
        return True
    if e.kind in ("add", "mul"):
        return all(_rational_in(a, x) for a in e.args)
    if e.kind == "pow":
        return e.args[1].is_number() and api.denominator(e.args[1]) == 1 and _rational_in(e.args[0], x)
    return False


def _linear_factors(p, x, sample=None, quads=None):
    """p = c * prod (a + b x)^m: (c, [(a, b, m)]) with a, b free of x, or _NotElliptic. A quadratic factor
    f + g x + h x^2 is split at its roots: complex conjugate (written with I sqrt(4 f h - g^2)) when its
    discriminant is negative at the sample point, else real."""
    c, out = api._as_expr(1), []
    for g in (api.factor(p).args if api.factor(p).kind == "mul" else [api.factor(p)]):
        m = 1
        if g.kind == "pow" and g.args[1].is_number():
            g, m = g.args[0], int(g.args[1].to_python())
        if x not in api.free_symbols(g):
            c = c * g ** m
            continue
        co = api.coefficients(api.expand(g), x)
        zero = api._as_expr(0)
        if set(co) - {0, 1, 2}:
            raise _NotElliptic()
        if 2 in co:                                  # h (x - r1) (x - r2)
            f0, g1, h2 = co.get(0, zero), co.get(1, zero), co[2]
            disc = g1 ** 2 - 4 * f0 * h2
            dv = _value(disc, sample)
            root = api.sqrt(disc) if dv.real > 0 else api.I * api.sqrt(-disc)
            if dv.real <= 0 and quads is not None and m % 2:
                quads.append((api.cancel(f0 / h2), api.cancel(g1 / h2)))   # monic x^2 + g x + f
            c = c * h2 ** m
            for sg in (1, -1):
                out.append((-(-g1 + sg * root) / (2 * h2), api._as_expr(1), m))
            continue
        out.append((co.get(0, zero), co[1], m))
    return c, out


class _Carlson:
    """Carlson's U-variables for the factors (a_i, b_i), i < 4, on [y, x] (DLMF 19.29.1-19.29.9)."""

    def __init__(self, F, lo, hi, signed=False):
        # signed: the homogeneous forms with V = (x - y) U and explicit odd powers of x - y, valid for x on
        # either side of y (Carlson's U-forms hold for x > y): 2 (x - y) R_F(V^2...), (x - y)^3 R_D, R_J, (x - y) R_C
        self.F = F
        self._u2 = {}
        self.signed = signed and hi is not api.oo and lo is not -api.oo
        self.L = hi - lo if self.signed else api._as_expr(1)
        self.lo, self.hi = lo, hi
        inf_hi, inf_lo = hi is api.oo, lo is -api.oo
        self.inf = inf_hi or inf_lo
        if inf_hi and inf_lo:
            raise _NotElliptic()
        self.X = None if inf_hi else [api.sqrt(a + b * hi) for a, b in F]
        self.Y = None if inf_lo else [api.sqrt(a + b * lo) for a, b in F]

    def d(self, i, j, F5=None):
        (ai, bi), (aj, bj) = self.F[i] if i < 4 else F5, self.F[j] if j < 4 else F5
        return ai * bj - aj * bi

    def U(self, i, j):
        k, l = [m for m in range(4) if m not in (i, j)]
        X, Y, F = self.X, self.Y, self.F
        if self.hi is api.oo:      # DLMF 19.29.5
            return api.sqrt(F[i][1]) * api.sqrt(F[j][1]) * Y[k] * Y[l] + Y[i] * Y[j] * api.sqrt(F[k][1]) * api.sqrt(F[l][1])
        if self.lo is -api.oo:     # DLMF 19.29.6
            nb = lambda m: api.sqrt(-F[m][1])
            return X[i] * X[j] * nb(k) * nb(l) + nb(i) * nb(j) * X[k] * X[l]
        return (X[i] * X[j] * Y[k] * Y[l] + Y[i] * Y[j] * X[k] * X[l]) / (self.hi - self.lo)

    def U2(self, i, j):        # U^2, or V^2 = ((x - y) U)^2 when signed
        key = (min(i, j), max(i, j))
        if key not in self._u2:
            self._u2[key] = _simp(self.U(i, j) ** 2 * self.L ** 2)
        return self._u2[key]

    def rf(self):              # int dt / sqrt(s) = 2 R_F(U12^2, U13^2, U23^2)
        return 2 * self.L * api.carlsonRF(self.U2(0, 1), self.U2(0, 2), self.U2(1, 2))

    def second(self, al, de):  # 19.29.7: int (a_al + b_al t) / ((a_de + b_de t) sqrt(s)) dt
        be, ga = [m for m in range(4) if m not in (al, de)]
        X, Y = self.X, self.Y
        return (api.rational(2, 3) * self.d(al, be) * self.d(al, ga) * self.L ** 3 *
                api.carlsonRD(self.U2(al, be), self.U2(al, ga), self.U2(al, de)) +
                2 * X[al] * Y[al] / (X[de] * Y[de] * self.U(al, de)))

    def third(self, al, F5):   # 19.29.8: int (a_al + b_al t) / ((a5 + b5 t) sqrt(s)) dt
        be, ga, de = [m for m in range(4) if m != al]
        X, Y = self.X, self.Y
        X5, Y5 = api.sqrt(F5[0] + F5[1] * self.hi), api.sqrt(F5[0] + F5[1] * self.lo)
        d = lambda i, j: self.d(i, j, F5)
        da5 = d(al, 4)
        L = self.L
        U52 = api.expand(self.U2(al, be) - d(al, ga) * d(al, de) * d(be, 4) / da5 * L ** 2)
        S = (X[be] * X[ga] * X[de] * Y5 ** 2 / X[al] + Y[be] * Y[ga] * Y[de] * X5 ** 2 / Y[al]) / (self.hi - self.lo) * L
        Q2 = X5 ** 2 * Y5 ** 2 * U52 / (X[al] ** 2 * Y[al] ** 2)
        return (api.rational(2, 3) * d(al, be) * d(al, ga) * d(al, de) / da5 * L ** 3 *
                api.carlsonRJ(self.U2(0, 1), self.U2(0, 2), self.U2(1, 2), U52) + 2 * L * api.carlsonRC(api.expand(S ** 2), Q2))


def _sample_point(lo, hi):
    if lo is -api.oo and hi is api.oo:
        return api._as_expr(0)
    if lo is -api.oo:
        return hi - 1
    if hi is api.oo:
        return lo + 1
    return (lo + hi) / 2


def definite(f, x, lo, hi, sample=None, form="auto", conditions=None, signed=False):
    """int_lo^hi f dx when f = R(x) / sqrt(cubic or quartic) (real or complex conjugate roots), or None when
    the integrand is not of this kind. sample: parameter values in the region of validity (they orient the
    factors; the closed form holds where the factors keep their signs). form="auto": the shorter of the
    Legendre and Carlson forms; "legendre": F, E, Pi with
    collected coefficients where the Carlson arguments are real (else Carlson terms remain); "carlson": R_F,
    R_D, R_J, R_C as Carlson's reduction gives them. conditions: a list that receives the region of validity
    (each oriented factor nonnegative at the finite limits, the poles off the interval, lo < hi)."""
    sample = sample or {}
    f = api._as_expr(f)
    lo, hi = (v if v is api.oo or v is -api.oo else api._as_expr(v) for v in (lo, hi))
    _SIGNED.append(signed)
    try:
        r, conds = _solve(f, x, lo, hi, sample)
    finally:
        _SIGNED.pop()
    if signed:          # valid on both sides of the base point: the Carlson form only
        if r is None or api.leaf_count(r) > _MAX_LEAVES or not _evaluable(r, sample):
            return None
        return r
    if r is None:
        try:            # fourth roots of a quadratic (G&R 3.18): y = Q^(1/4)
            c4 = []
            r = _quartic_root_definite(f, x, lo, hi, sample, c4)
            conds = c4
            if r is not None and api.leaf_count(r) > _MAX_LEAVES:
                r = None
        except _NotElliptic:
            r = None
    if r is None:
        return None
    if conditions is not None:
        seen = set()
        for c in conds:
            if api.free_symbols(c) and str(c) not in seen:
                seen.add(str(c))
                conditions.append(c)
    if api.leaf_count(r) > _MAX_LEAVES or not _evaluable(r, sample):
        return None                                    # an unusable size (complex roots with symbolic data)
    if form == "carlson":
        return r
    try:
        L = to_legendre(r, sample, rc=False)
        L = _pi_transform(L, sample)
        c = compact(to_legendre(L, sample), sample)
    except Exception:  # noqa: BLE001 - the Carlson form stands
        return r
    if not _evaluable(c, sample):
        return r
    if form == "legendre":
        return c
    return c if api.leaf_count(c) <= api.leaf_count(r) else r


_MAX_LEAVES = 4000
_SIGNED = []            # definite(..., signed=True) in progress: Carlson's homogeneous two-sided forms


def _definite(f, x, lo, hi, sample, conds=None):
    conds = [] if conds is None else conds
    R, bases = _split(f, x)
    mid = _sample_point(lo, hi)
    if lo is not -api.oo and hi is not api.oo:
        conds.append(api.lt(lo, hi))

    def nonnegative(a, b, strict=False):                 # a + b t >= 0 on the interval (linear: at its ends)
        rel = api.lt if strict else api.le
        for end, sgn in ((lo, -1), (hi, 1)):
            if end is api.oo or end is -api.oo:
                conds.append(rel(0, sgn * b) if api.free_symbols(b) else api.true)
            else:
                conds.append(rel(0, a + b * end))
    const = api._as_expr(1)
    factors = []           # Carlson's linear factors (a, b): real ones positive on the interval, complex pairs
    quads = []             # complex pairs as monic quadratics (f, g) (DLMF 19.29.24)
    s = api._as_expr(1)    # the radicand without radicals: prod of the factors as polynomials
    for base in bases:
        k = api._as_expr(1)
        t = api.factor(api.together(base))
        for g in (t.args if t.kind == "mul" else [t]):
            m = 1
            if g.kind == "pow" and g.args[1].is_number() and api.denominator(g.args[1]) == 1:
                g, m = g.args[0], int(g.args[1].to_python())
            if x not in api.free_symbols(g):
                k = k * g ** m
                continue
            lin, lead = _split_factor(g, x, sample, mid, quads if m % 2 else None)
            sigma = 1
            for a, b, flip in lin:
                sigma = -sigma if flip else sigma
                if abs(_value(a, sample).imag) < 1e-30 and abs(_value(b, sample).imag) < 1e-30:
                    nonnegative(a, b, strict=m < 0 and m % 2 == 0)
                    for end in (lo, hi):
                        if end is not api.oo and end is not -api.oo:
                            _register(a + b * end)
                if m % 2:
                    factors.append((a, b))
            L = api.cancel(g / (lead * sigma))           # g = lead * sigma * L, L = prod (oriented linear factors)
            k = k * (lead * sigma) ** m
            # base^(-1/2) holds L^(-m/2) = L^((1 - m)/2) / sqrt(L) for odd m (m may be negative)
            R = R * L ** ((1 - m) // 2 if m % 2 else -m // 2)
            if m % 2:
                s = s * L
        kv = _value(k, sample)
        if kv.real > 0:
            const = const / api.sqrt(k)
            conds.append(api.lt(0, k))
        else:                                          # sqrt of a negative base: I sqrt(-base)
            const = const / (api.I * api.sqrt(-k))
            conds.append(api.lt(k, 0))
    h = len(factors)
    if h not in (3, 4):
        raise _NotElliptic()
    s = api.expand(s)
    B, G = _reduce(api.together(R), s, x, h)
    F4 = factors + [(api._as_expr(1), api._as_expr(0))] if h == 3 else factors
    if (lo is -api.oo or hi is api.oo) and (set(B) != {"one"} or G != 0):
        return _infinite(f, x, lo, hi, sample, conds, factors)
    signed = bool(_SIGNED and _SIGNED[-1])
    C = _Carlson(F4, lo, hi, signed)
    total = api._as_expr(0)
    ends = [e for e in (lo, hi) if e is not api.oo and e is not -api.oo]

    def root_term(de):     # int dt / ((t - c_de) sqrt(s)), c_de the root of factor de (19.29.7, 19.29.15)
        l = next(m for m in range(4) if m != de and _value(C.d(m, de), sample) != 0
                 and abs(_value(C.U(m, de), sample)) > 1e-30)
        Ie = (F4[de][1] * C.second(l, de) - F4[l][1] * C.rf()) / C.d(l, de)
        return F4[de][1] * Ie

    def x_term():          # int t dt / sqrt(s): t = ((a + b t) - a)/b
        one = (api._as_expr(1), api._as_expr(0))
        al = _pick(C, F4, sample, None if h == 3 else one)
        a, b = F4[al]
        I = C.second(al, 3) if h == 3 else C.third(al, one)
        return (I - a * C.rf()) / b

    def boundary(G):       # [G sqrt(s)]: prod sqrt(a_i + b_i t) = sqrt(s(t)) (conjugate pairs, positive factors)
        if G == 0:
            return api._as_expr(0)
        return (api.substitute(G, {x: hi}) * api.sqrt(api.substitute(s, {x: hi})) -
                api.substitute(G, {x: lo}) * api.sqrt(api.substitute(s, {x: lo})))

    def one_term():
        if quads and lo is not -api.oo and not signed:
            real = [(a, b) for a, b in factors if abs(_value(b, sample).imag) < 1e-30 and abs(_value(a, sample).imag) < 1e-30]
            return _rf_quadratic(real, quads, lo, hi)
        return C.rf()

    def x2_term():         # x^2 = u^2 + 2 c u + c^2, u = x - c_de; u^2/sqrt(s) = [d(sqrt(s)/u) + s1/2 /(u sqrt s) - s3/2 u/sqrt(s)]/s4
        de = next((i for i in range(4) if not any(api.cancel(F4[i][0] + F4[i][1] * e) == 0 for e in ends)
                   and abs(_value(F4[i][0], sample).imag) < 1e-30), None)
        if de is None:
            de = next(i for i in range(4) if not any(api.cancel(F4[i][0] + F4[i][1] * e) == 0 for e in ends))
        c = api.cancel(-F4[de][0] / F4[de][1])
        s1 = api.substitute(api.diff(s, x), {x: c})
        s3 = api.substitute(api.diff(s, x, 3), {x: c}) / 6
        s4 = api.coefficients(s, x)[4]
        u2 = (boundary(1 / (x - c)) + s1 / 2 * root_term(de) - s3 / 2 * (x_term() - c * one_term())) / s4
        return u2 + 2 * c * (x_term() - c * one_term()) + c ** 2 * one_term()

    def third(c):
        cv = _value(c, sample)
        if abs(cv.imag) < 1e-30:                       # a real pole off the interval
            for end in (lo, hi):
                if end is not api.oo and end is not -api.oo:
                    _register(end - c)
            lv = _value(mid - c, sample).real
            nonnegative(-c if lv > 0 else c, api._as_expr(1) if lv > 0 else api._as_expr(-1), strict=True)
        return _third_kind(C, F4, sample, c, x, s, lo, hi, mid)

    def extra_term(A, q):  # int A/q / sqrt(s), q prime to s
        co = api.coefficients(api.expand(q), x)
        zero = api._as_expr(0)
        if max(co) == 2 and api.cancel(co.get(1, zero) ** 2 - 4 * co.get(0, zero) * co[2]) == 0:
            # a double pole q = h (x - c)^2 (a square not seen by factor):
            # 1/(u^2 sqrt s) = [-d(sqrt(s)/u) - s1/2 /(u sqrt s) + s3/2 u/sqrt(s) + s4 u^2/sqrt(s)] / s0
            h2 = co[2]
            c = api.cancel(-co.get(1, zero) / (2 * h2))
            ac = api.coefficients(api.expand(A), x)
            A1 = ac.get(1, zero)
            Ac = api.substitute(A, {x: c})
            s0 = api.substitute(s, {x: c})
            s1 = api.substitute(api.diff(s, x), {x: c})
            s3 = api.substitute(api.diff(s, x, 3), {x: c}) / 6
            s4 = api.coefficients(s, x).get(4, zero)
            u1 = x_term() - c * one_term()
            u2 = (x2_term() - 2 * c * x_term() + c ** 2 * one_term()) if s4 != 0 else zero
            inv2 = (-boundary(1 / (x - c)) - s1 / 2 * third(c) + s3 / 2 * u1 + s4 * u2) / s0
            return Ac / h2 * inv2 + A1 / h2 * third(c)
        out = zero
        for c, beta in _partial_roots(A, q, x, sample):
            out = out + beta * third(c)
        return out

    for kind, coef in B.items():
        if kind == "one":
            total = total + coef * one_term()
        elif kind == "x":
            total = total + coef * x_term()
        elif kind == "x2":
            total = total + coef * x2_term()
        else:
            total = total + extra_term(coef, kind[1])
    return const * (total + boundary(G))


def _split_factor(g, x, sample, mid, quads=None):
    """An irreducible factor g (degree 1, 2, or an even quartic) as lead * sigma * prod (a_i + b_i x): the linear
    factors (a, b, flipped) oriented positive on the interval when real; complex pairs as x - root. quads
    receives each complex pair as a monic quadratic (f, g)."""
    co = api.coefficients(api.expand(g), x)
    zero = api._as_expr(0)
    deg = max(co)
    if deg == 1:
        a, b = co.get(0, zero), co[1]
        if _value(a + b * mid, sample).real < 0:
            return [(-a, -b, True)], api._as_expr(1)
        return [(a, b, False)], api._as_expr(1)
    if deg == 2:
        f0, g1, h2 = co.get(0, zero), co.get(1, zero), co[2]
        return _split_quadratic(f0 / h2, g1 / h2, x, sample, mid, quads), h2
    if deg == 4 and set(co) <= {0, 2, 4}:            # x^4 + p x^2 + q = (x^2 + al x + be)(x^2 - al x + be)
        h4 = co[4]
        p, q = co.get(2, zero) / h4, co.get(0, zero) / h4
        if _value(q, sample).real > 0:
            be = _psqrt(q, sample)
            al2 = 2 * be - p
            if _value(al2, sample).real > 0:
                al = _psqrt(al2, sample)
                out = _split_quadratic(be, al, x, sample, mid, quads) + _split_quadratic(be, -al, x, sample, mid, quads)
                return out, h4
    raise _NotElliptic()


def _split_quadratic(f0, g1, x, sample, mid, quads):
    """x^2 + g1 x + f0 as two linear factors: complex conjugate when the discriminant is negative at the sample
    (recorded in quads), else real and oriented."""
    disc = g1 ** 2 - 4 * f0
    one = api._as_expr(1)
    if _value(disc, sample).real < 0:
        if quads is not None:
            quads.append((f0, g1))
        root = api.I * _psqrt(-disc, sample)
        return [((g1 - sg * root) / 2, one, False) for sg in (1, -1)]
    root = _psqrt(disc, sample)
    out = []
    for sg in (1, -1):
        a = (g1 - sg * root) / 2                      # x + a with a = (g1 -+ sqrt(disc))/2
        if _value(a + mid, sample).real < 0:
            out.append((-a, -one, True))
        else:
            out.append((a, one, False))
    return out


def _partial_roots(A, q, x, sample):
    """A/q = sum beta/(x - c) over the (simple) roots of q, degree 1 or 2 (complex roots with I)."""
    co = api.coefficients(api.expand(q), x)
    zero = api._as_expr(0)
    if max(co) == 1:
        c = api.cancel(-co.get(0, zero) / co[1])
        return [(c, api.cancel(api.substitute(A, {x: c}) / co[1]))]
    if max(co) == 2:
        f0, g1, h2 = co.get(0, zero), co.get(1, zero), co[2]
        disc = g1 ** 2 - 4 * f0 * h2
        root = api.sqrt(disc) if _value(disc, sample).real > 0 else api.I * api.sqrt(-disc)
        out = []
        for sg in (1, -1):
            c = (-g1 + sg * root) / (2 * h2)
            out.append((c, api.substitute(A, {x: c}) / (2 * h2 * c + g1)))
        return out
    if max(co) == 4 and set(co) <= {0, 2, 4}:          # roots +-sqrt(y), y the roots of h y^2 + p y + q
        h4, p2, q0 = co[4], co.get(2, zero), co.get(0, zero)
        disc = p2 ** 2 - 4 * h4 * q0
        dv = _value(disc, sample)
        root = api.sqrt(disc) if (abs(dv.imag) < 1e-30 and dv.real > 0) else api.I * api.sqrt(-disc)
        dq = api.diff(q, x)
        out = []
        for sg in (1, -1):
            yv = (-p2 + sg * root) / (2 * h4)
            for sx in (1, -1):
                c = sx * api.sqrt(yv)
                out.append((c, api.substitute(A, {x: c}) / api.substitute(dq, {x: c})))
        return out
    raise _NotElliptic()


def _pick(C, F4, sample, F5, allow_const=False):
    """A factor al for 19.29.7/19.29.8: X_al, Y_al nonzero, and U_al5^2 nonzero for a fifth factor F5."""
    for al in range(4):
        if F4[al][1] == 0 and not allow_const:
            continue
        if any(v is not None and v == 0 for v in ((C.X or [None] * 4)[al], (C.Y or [None] * 4)[al])):
            continue
        if F5 is not None:
            be = next(m for m in range(4) if m != al)
            ga, de = [m for m in range(4) if m not in (al, be)]
            d = lambda i, j: C.d(i, j, F5)
            if _value(d(al, 4), sample) == 0:
                continue
            u52 = C.U2(al, be) - d(al, ga) * d(al, de) * d(be, 4) / d(al, 4)
            if abs(_value(u52, sample)) < 1e-30:
                continue
        elif F4[3][1] == 0 and abs(_value(C.U(al, 3), sample)) < 1e-30:
            continue
        return al
    raise _NotElliptic()


def _reduce(R, s, x, h):
    """R / sqrt(s) = d(G sqrt(s)) + (alpha0 + alpha1 x [+ alpha2 x^2]) / sqrt(s) + sum A_j/q_j / sqrt(s), with
    q_j the irreducible factors of the denominator of R prime to s: all over Q(parameters), no radicals.
    ({"one" | "x" | "x2" | ("extra", q_j): coefficient or numerator A_j}, G)."""
    from .algebra import solve_linear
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
        u = api.symbol(f"wsCarlson{len(unknowns) + 1}")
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
    basis = {"one": fresh()}                           # polynomials of degree <= h - 2
    if h >= 3:
        basis["x"] = fresh()
    if h == 4:
        basis["x2"] = fresh()
    Bx = basis["one"] + (basis["x"] * x if h >= 3 else 0) + (basis["x2"] * x ** 2 if h == 4 else 0)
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
    out = {k: api.cancel(sol[u]) for k, u in basis.items()}
    out = {k: v for k, v in out.items() if v != 0}
    for g, A in extra.items():
        a = api.cancel(api.substitute(A, dict(sol)))
        if a != 0:
            out[("extra", g)] = a
    return out, api.cancel(api.substitute(G, dict(sol)))


def _infinite(f, x, lo, hi, sample, conds=None, factors=()):
    """An infinite limit with reduction terms: x = r + 1/u (or r - 1/u) about the nearest real root r of the
    radicand beyond the finite limit (the degree stays, no parameter-dependent degeneracy), onto
    u in (0, 1/|end - r|]; without such a root, about end -+ 1 onto (0, 1]."""
    if lo is -api.oo and hi is api.oo:
        return (_definite(f, x, lo, api._as_expr(0), sample, conds) +
                _definite(f, x, api._as_expr(0), hi, sample, conds))
    u = api.symbol("wsCarlsonT")
    end = lo if hi is api.oo else hi
    sgn = 1 if hi is api.oo else -1
    ev = _value(end, sample).real
    best = None
    for a, b in factors:
        if abs(_value(b, sample).imag) > 1e-30 or abs(_value(a, sample).imag) > 1e-30 or _value(b, sample) == 0:
            continue
        root = api.cancel(-a / b)
        rv = _value(root, sample).real
        if sgn * (ev - rv) > 1e-12 and (best is None or sgn * (rv - best[1]) > 0):
            best = (root, rv)
    if best is not None:
        r0 = best[0]
        top = api.cancel(sgn / (end - r0))
    else:
        r0, top = end - sgn, api._as_expr(1)
    g = api.substitute(f, {x: r0 + sgn / u}) / u ** 2
    return _definite(_regular(g, u), u, api._as_expr(0), top, sample, conds)


def _regular(g, u):
    """g with each half-integer power of a rational function of u written over its together'd form."""
    def visit(n):
        if n.kind in ("number", "symbol", "constant") or u not in api.free_symbols(n):
            return n
        n = api.rebuild(n, [visit(a) for a in n.args])
        if n.kind == "pow" and _half_integer(n.args[1]):
            return api.together(n.args[0]) ** n.args[1]
        return n
    return visit(g)


# ---------------------------------------------------------------- Carlson to Legendre (real arguments)

def _simp(e):
    from .calculus import simplify_full
    try:
        return api.factor(api.together(api.expand(e)))
    except Exception:  # noqa: BLE001
        return simplify_full(e)


def _legendre_parts(args, sample):
    """For real arguments at the sample, sorted A <= B <= C (values): A, B, C, sin^2 phi = (C - A)/C,
    m = (C - B)/(C - A); None when an argument is not real positive or two coincide."""
    vals = [_value(a, sample) for a in args]
    if any(abs(v.imag) > 1e-25 * max(1, abs(v.real)) or v.real < 0 for v in vals):
        return None
    order = sorted(range(len(args)), key=lambda i: vals[i].real)
    A, B, C = (args[i] for i in order)
    if vals[order[2]].real - vals[order[0]].real < 1e-25:
        return None
    ca = _simp(C - A)
    return A, B, C, ca, _simp(ca / C), _simp((C - B) / ca)


def to_legendre(expr, sample=None, rc=True):
    """R_F, R_D, R_J and R_C with real positive arguments (at the sample point of the parameters) in Legendre's
    F, E, Pi (amplitude asin sqrt(...), parameter m) and elementary functions; other terms unchanged."""
    from .calculus import _walk
    sample = sample or {}

    def conv(n, new):
        if n.kind != "call":
            return api.rebuild(n, new) if new else n
        name = n.name
        if name == "carlsonRF":
            p = _legendre_parts(new, sample)
            if p:
                A, B, C, ca, s2, m = p
                return api.ellipticF(api.asin(api.sqrt(s2)), m) / api.sqrt(ca)
        elif name == "carlsonRD":
            p = _legendre_parts(new, sample)
            if p:
                A, B, C, ca, s2, m = p
                phi = api.asin(api.sqrt(s2))
                F = api.ellipticF(phi, m)
                rf = F / api.sqrt(ca)
                rd = 3 * (F - api.ellipticE(phi, m)) / (m * ca ** api.rational(3, 2))      # R_D(A, B, C)
                z = new[2]
                if z == C:
                    return rd
                if z == B:   # DLMF 19.21.7: (B - A) R_D(A, C, B) + (C - A) R_D(A, B, C) = 3 R_F - 3 sqrt(A/(B C))
                    return (3 * rf - 3 * api.sqrt(_simp(A / (B * C))) - _simp(C - A) * rd) / _simp(B - A)
                if z == A:   # (A - B) R_D(B, C, A) + (C - B) R_D(A, B, C) = 3 R_F - 3 sqrt(B/(A C))
                    return (3 * rf - 3 * api.sqrt(_simp(B / (A * C))) - _simp(C - B) * rd) / _simp(A - B)
        elif name == "carlsonRJ":
            p = _legendre_parts(new[:3], sample)
            pv = _value(new[3], sample)
            # p > 0: 1 - n sin^2 phi = P/C > 0; for p < 0 (Cauchy principal value) Pi would cross its pole.
            # P must keep its sign on the region (an antiderivative's region: its factors are sign-fixed)
            if p and abs(pv.imag) < 1e-25 and pv.real > 0 and _sign_fixed_all(new[3], sample):
                A, B, C, ca, s2, m = p
                phi = api.asin(api.sqrt(s2))
                nn = _simp((C - new[3]) / ca)
                return 3 * (api.ellipticPi(nn, phi, m) - api.ellipticF(phi, m)) / (nn * ca ** api.rational(3, 2))
        elif name == "carlsonRC" and rc:
            A, B = new
            va, vb = _value(A, sample), _value(B, sample)
            if (abs(va.imag) < 1e-25 and abs(vb.imag) < 1e-25 and va.real >= 0 and _sign_fixed_all(A, sample)
                    and _sign_fixed_all(B, sample)):
                if vb.real > va.real:
                    return api.acos(api.sqrt(_simp(A / B))) / api.sqrt(_simp(B - A))
                if 0 < vb.real < va.real:
                    return api.acosh(api.sqrt(_simp(A / B))) / api.sqrt(_simp(A - B))
                if vb.real < 0:             # Cauchy principal value: sqrt(A/(A - B)) R_C(A - B, -B)
                    return api.sqrt(_simp(A / (A - B))) * api.acosh(api.sqrt(_simp((A - B) / -B))) / api.sqrt(_simp(A))
        return api.rebuild(n, new)
    return _walk(api._as_expr(expr), conv, {})


# ---------------------------------------------------------------- compact real forms

_ELLIPTIC = ("ellipticF", "ellipticE", "ellipticPi", "ellipticK", "carlsonRF", "carlsonRD", "carlsonRJ", "carlsonRC")


# ---------------------------------------------------------------- the region of an antiderivative
#
# An indefinite integral holds on the interval of the variable around the sample where the radicand's factors
# keep their signs. Simplifications that use a sign at the sample (sqrt(g^2) -> +-g, splitting sqrt(g h)) are
# made only for factors whose sign is fixed there: free of the region's variables, or (up to a constant factor)
# one of the registered region factors (the oriented radicand factors, real poles, quadratics without real
# roots).

_REGION = []


class region:
    """Within the block, factors depending on vars count as sign-fixed only when registered."""

    def __init__(self, vars, factors=()):
        self.vars, self.factors = frozenset(vars), [api.expand(f) for f in factors]

    def __enter__(self):
        _REGION.append(self)
        return self

    def __exit__(self, *exc):
        _REGION.remove(self)


def _register(factor):
    for r in _REGION:
        if api.free_symbols(factor) & r.vars:
            r.factors.append(api.expand(factor))


def _sign_fixed(g, sample=None):
    for r in _REGION:
        if not (api.free_symbols(g) & r.vars):
            continue
        ok = False
        for f in r.factors:
            try:
                q = api.cancel(g / f)
            except Exception:  # noqa: BLE001
                continue
            if not (api.free_symbols(q) & r.vars):
                ok = True
                break
        if not ok and len(r.vars) == 1:             # a quadratic in the variable without real roots
            (v,) = r.vars
            try:
                co = api.coefficients(api.expand(g), v)
                if set(co) <= {0, 1, 2} and 2 in co and sample is not None:
                    zero = api._as_expr(0)
                    disc = co.get(1, zero) ** 2 - 4 * co.get(0, zero) * co[2]
                    ok = _value(disc, sample).real < 0
            except Exception:  # noqa: BLE001
                ok = False
        if not ok:
            return False
    return True


def _sign_fixed_all(e, sample):
    """Every factor of e has a fixed sign on the region (always true outside a region block)."""
    if not _REGION:
        return True
    try:
        t = api.factor(api.together(e))
    except Exception:  # noqa: BLE001
        return False
    for g in (t.args if t.kind == "mul" else [t]):
        if g.kind == "pow":
            g = g.args[0]
        if api.free_symbols(g) and not _sign_fixed(g, sample):
            return False
    return True


def _split_radicals(e, sample):
    """Every half-integer power of a quantity positive at the sample written as a product of powers of its
    factors, each oriented positive (sqrt((a - u)(u - c)/(b - u)) -> sqrt(a - u) sqrt(u - c) / sqrt(b - u)):
    valid on the region of the sample, and it lets the rational kernel cancel radicals."""
    from .calculus import _walk

    def visit(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind != "pow" or not _half_integer(n.args[1]) or not api.free_symbols(n.args[0]):
            return n
        base, q = n.args
        v = _value(base, sample)
        if abs(v.imag) > 1e-25 * max(1, abs(v.real)) or v.real <= 0:
            return n
        t = api.factor(api.together(base))
        out, sign = api._as_expr(1), 1
        gs = t.args if t.kind == "mul" else [t]
        for g in gs:                                   # every factor's sign must be fixed on the region
            gg = g.args[0] if g.kind == "pow" else g
            if api.free_symbols(gg) and not _sign_fixed(gg, sample):
                return n
        for g in gs:
            k = 1
            if g.kind == "pow" and g.args[1].is_number() and api.denominator(g.args[1]) == 1:
                g, k = g.args[0], int(g.args[1].to_python())
            if not api.free_symbols(g):
                out = out * g ** (k * q) if _value(g, sample).real > 0 else out * (-g) ** (k * q)
                if _value(g, sample).real < 0 and k % 2:
                    sign = -sign
                continue
            if _value(g, sample).real < 0:
                g = -g
                if k % 2:
                    sign = -sign
            out = out * api.sqrt(g) ** (2 * k * q)
        return out if sign > 0 else n
    return _walk(e, visit, {})


def _merge_radicals(e, sample):
    """A product's square roots of quantities positive at the sample gathered into one:
    sqrt(a) sqrt(b) / sqrt(c) -> sqrt(a b / c) (other radicals stay apart)."""
    from .calculus import _walk

    def visit(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind != "mul":
            return n
        rad, rest = api._as_expr(1), api._as_expr(1)
        count = 0
        for g in n.args:
            if g.kind == "pow" and _half_integer(g.args[1]) and api.free_symbols(g.args[0]) and _positive(g.args[0], sample):
                q, base = g.args[1], g.args[0]
                if _value(q, {}).real > 0:                # base^q = base^(q - 1/2) sqrt(base)
                    rest, rad = rest * base ** (q - api.rational(1, 2)), rad * base
                else:                                    # base^q = base^(q + 1/2) sqrt(1/base)
                    rest, rad = rest * base ** (q + api.rational(1, 2)), rad / base
                count += 1
            else:
                rest = rest * g
        return n if count < 2 else rest * api.sqrt(rad)
    return _walk(e, visit, {})


def compact(expr, sample=None):
    """expr (a sum of Legendre or Carlson terms and algebraic terms) with radicals of positive quantities
    normalised, coefficients of each elliptic function collected and simplified."""
    sample = sample or {}
    e = _split_radicals(api._as_expr(expr), sample)
    e = _simplify_arguments(e, sample)
    groups = {}
    terms = api.expand(e)
    for t in (terms.args if terms.kind == "add" else [terms]):
        atoms = [g for g in (t.args if t.kind == "mul" else [t]) if g.kind == "call" and g.name in _ELLIPTIC]
        key = atoms[0] if len(atoms) == 1 else None
        coef = t / key if key is not None else t
        groups[key] = groups.get(key, 0) + coef
    out = api._as_expr(0)
    for key in sorted(groups, key=lambda k: (k is None, str(k))):
        c = api.factor(api.together(groups[key]))
        if c == 0:
            continue
        c = _merge_radicals(c, sample)
        out = out + (c * key if key is not None else c)
    return _merge_radicals(out, sample)


# ---------------------------------------------------------------- characteristic transformations of Pi
#
# With c = csc^2 phi (Mathematica's Pi(n; phi | m)), verified numerically against DLMF 19.7.8-19.7.10:
#   n* = m/n:            Pi(n) + Pi(n*) = F + sqrt(c) R_C((c - 1)(c - m), (c - n)(c - n*))
#   n* = (m - n)/(1 - n): (m - n) Pi(n) + (m - n*) Pi(n*) = m F - n n* sqrt(c - 1) R_C(c (c - m), (c - n)(c - n*))
#   n* = m(1 - n)/(m - n): (1 - n) Pi(n) + (1 - n*) Pi(n*) = F + (1 - n - n*) sqrt(c - m) R_C(c (c - 1), (c - n)(c - n*))
# A Pi term is moved to the characteristic for which the R_C parts of the whole expression cancel (Carlson's
# third-kind formula brings an R_C that G&R's characteristic does not need).

def _transforms(n, phi, m):
    c = _simp(1 / api.sin(phi) ** 2)
    out = []
    ns = _simp(m / n)                       # (lam, lam*, rhs): lam Pi(n) + lam* Pi(n*) = rhs
    out.append((ns, 1, 1, api.ellipticF(phi, m), api.sqrt(c) * api.carlsonRC(_simp((c - 1) * (c - m)), _simp((c - n) * (c - ns)))))
    ns = _simp((m - n) / (1 - n))
    out.append((ns, m - n, m - ns, m * api.ellipticF(phi, m),
                -n * ns * api.sqrt(_simp(c - 1)) * api.carlsonRC(_simp(c * (c - m)), _simp((c - n) * (c - ns)))))
    ns = _simp(m * (1 - n) / (m - n))
    out.append((ns, 1 - n, 1 - ns, api.ellipticF(phi, m),
                (1 - n - ns) * api.sqrt(_simp(c - m)) * api.carlsonRC(_simp(c * (c - 1)), _simp((c - n) * (c - ns)))))
    return out


def _rc_part(e):
    terms = api.expand(e)
    out = api._as_expr(0)
    for t in (terms.args if terms.kind == "add" else [terms]):
        if any(n.kind == "call" and n.name == "carlsonRC" for n in _calls(t)):
            out = out + t
    return out


def _calls(e):
    """The distinct call nodes of e (a DAG walk)."""
    stack, seen, out = [e], set(), []
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "call":
            out.append(n)
        stack.extend(n.args)
    return out


def _near_zero(e, sample):
    for shift in (0, 1):
        pt = {k: v + api.rational(shift, 997 + 2 * i) for i, (k, v) in enumerate(sorted(sample.items(), key=lambda kv: str(kv[0])))}
        try:
            v = api.evaluate(api.substitute(e, pt) if pt else e, backend="arb", digits=30)
        except Exception:  # noqa: BLE001
            return False
        if abs(complex(v)) > 1e-25:
            return False
    return True


def _pi_transform(e, sample):
    rc = _rc_part(e)
    if rc == 0:
        return e
    for t in [n for n in _calls(e) if n.name == "ellipticPi" and len(n.args) == 3]:
        n, phi, m = t.args
        coef = api.cancel(api.diff(api.expand(api.substitute(e, {})), t)) if False else None
        terms = api.expand(e)
        coef = api._as_expr(0)
        for term in (terms.args if terms.kind == "add" else [terms]):
            fs = term.args if term.kind == "mul" else [term]
            if t in fs:
                coef = coef + term / t
        for ns, lam, lams, main, elem in _transforms(n, phi, m):
            # Pi(n) = (main + elem - lam* Pi(n*)) / lam
            if _near_zero(rc + coef * elem / lam, sample):
                rest = api.expand(e) - coef * t - rc
                return rest + coef * (main - lams * api.ellipticPi(ns, phi, m)) / lam
    return e


def _rf_quadratic(real, quads, y, x):
    """int_y^x dt / sqrt(Q1 Q2) with complex roots kept in real quadratics (DLMF 19.29.24-19.29.27):
    4 R_F(U, U + D12 + V, U + D12 - V), (x - y)^2 U = S1 S2, V^2 = D12^2 - D11 D22. Q2 is a monic quadratic
    x^2 + g x + f; Q1 the other quadratic, two real linear factors, or one (a cubic)."""
    inf = x is api.oo
    def quad_S(f, g):
        Q = lambda t: f + g * t + t ** 2
        if inf:      # S/x -> g + 2 y + 2 sqrt(Q(y))
            return g + 2 * y + 2 * api.sqrt(Q(y))
        return (api.sqrt(Q(x)) + api.sqrt(Q(y))) ** 2 - (x - y) ** 2
    f2, g2 = quads[-1]
    h2 = api._as_expr(1)
    if len(quads) == 2:
        f1, g1 = quads[0]
        S1, D11, D12 = quad_S(f1, g1), 4 * f1 - g1 ** 2, 2 * f1 + 2 * f2 - g1 * g2
    elif len(real) == 2:
        (a1, b1), (a2, b2) = real
        if inf:
            S1 = (api.sqrt(b1) * api.sqrt(a2 + b2 * y) + api.sqrt(a1 + b1 * y) * api.sqrt(b2)) ** 2
        else:
            S1 = (api.sqrt(a1 + b1 * x) * api.sqrt(a2 + b2 * y) + api.sqrt(a1 + b1 * y) * api.sqrt(a2 + b2 * x)) ** 2
        D11 = -(a1 * b2 - a2 * b1) ** 2
        D12 = 2 * a1 * a2 * h2 + 2 * b1 * b2 * f2 - (a1 * b2 + a2 * b1) * g2
    elif len(real) == 1:
        (a1, b1), = real
        S1 = b1 if inf else (api.sqrt(a1 + b1 * x) + api.sqrt(a1 + b1 * y)) ** 2
        D11, D12 = -b1 ** 2, 2 * a1 * h2 - b1 * g2
    else:
        raise _NotElliptic()
    D22 = 4 * f2 - g2 ** 2
    U = _simp(S1 * quad_S(f2, g2) if inf else S1 * quad_S(f2, g2) / (x - y) ** 2)
    V = api.sqrt(_simp(D12 ** 2 - D11 * D22))
    D12 = _simp(D12)
    return 4 * api.carlsonRF(U, U + D12 + V, U + D12 - V)


def _simplify_arguments(e, sample):
    """Parameters and characteristics simplified; an amplitude asin(sqrt(q)) with q simplified."""
    from .calculus import _walk

    def visit(n, new):
        if n.kind == "call" and n.name in ("ellipticF", "ellipticE", "ellipticPi") and len(new) >= 2:
            args = list(new)
            args[-1] = _simp(args[-1])
            if len(args) == 3:
                args[0] = _simp(args[0])
            phi = args[-2]
            if phi.kind == "call" and phi.name == "asin" and phi.args[0].kind == "pow" and phi.args[0].args[1] == api.rational(1, 2):
                args[-2] = api.asin(api.sqrt(_simp(phi.args[0].args[0])))
            return api.rebuild(n, args)
        return api.rebuild(n, new) if new else n
    return _walk(e, visit, {})


def _evaluable(e, sample):
    """The closed form has a value at its own sample point (no removable singularity there)."""
    try:
        api.evaluate(api.substitute(e, sample) if sample else e, backend="arb", digits=15)
        return True
    except Exception:  # noqa: BLE001
        return False


def _positive(e, sample):
    try:
        v = _value(e, sample)
    except Exception:  # noqa: BLE001
        return False
    return abs(v.imag) <= 1e-25 * max(1.0, abs(v.real)) and v.real > 0


def _third_kind(C, F4, sample, c, x, s, lo, hi, mid):
    """int dt / ((t - c) sqrt(s)) by 19.29.8 and 19.29.15. For a complex pole Carlson's formula holds only for
    some choices of the factor al and the orientation of t - c (branches of R_J, R_C): the candidates are
    checked against the numerical integral at the sample point."""
    from .integration import integrate_numeric
    cv = _value(c, sample)
    # a complex pole or complex factors: the branches of R_J, R_C are checked numerically
    complex_case = abs(cv.imag) > 1e-30 or any(abs(_value(a, sample).imag) > 1e-30 for a, _ in F4)
    orient = [1, -1] if complex_case else [1 if _value(mid - c, sample).real > 0 else -1]
    target = None
    for o in orient:
        a5, b5 = -c * o, api._as_expr(o)
        for al in range(4):
            try:
                if F4[al][1] == 0 and al != 3:
                    continue
                if any(v is not None and v == 0 for v in ((C.X or [None] * 4)[al], (C.Y or [None] * 4)[al])):
                    continue
                d5 = F4[al][0] * b5 - a5 * F4[al][1]
                if _value(d5, sample) == 0:
                    continue
                Ie = b5 * (b5 * C.third(al, (a5, b5)) - F4[al][1] * C.rf()) / d5
                if not _evaluable(Ie, sample):             # U_al5^2 = 0 or another singular choice
                    continue
                if not complex_case:
                    return Ie
                if target is None:
                    sub = lambda e: api.substitute(e, sample) if sample else e
                    v = integrate_numeric(sub(1 / ((x - c) * api.sqrt(s))), x, sub(lo), sub(hi), 20)
                    target = complex(v)
                if abs(_value(Ie, sample) - target) < 1e-12 * max(1, abs(target)):
                    return Ie
            except _NotElliptic:
                raise
            except Exception:  # noqa: BLE001 - a singular choice: the next one
                continue
    raise _NotElliptic()


def _even(f, x):
    try:
        return api.together(api.substitute(f, {x: -x}) - f) == 0
    except Exception:  # noqa: BLE001
        return False


def _even_definite(f, x, lo, hi, sample, conds):
    """f even in x: int_lo^hi through t = x^2 on [0, oo) (the interval split at 0, or mirrored)."""
    def nonneg(e):
        return e is api.oo or (e is not -api.oo and _value(e, sample).real >= 0)
    if nonneg(lo) and nonneg(hi):
        for end in (lo, hi):                           # the limits are >= 0 here by construction
            if end is not api.oo:
                _register(end)
        t = api.symbol("wsCarlsonS")
        g = api.substitute(f, {x: api.sqrt(t)}) / (2 * api.sqrt(t))
        sq = lambda e: e if e is api.oo else e ** 2
        conds.append(api.le(0, lo) if lo is not api.oo and api.free_symbols(lo) else api.true)
        return _definite(_regular(g, t), t, sq(lo), sq(hi), sample, conds)
    if not nonneg(lo) and not nonneg(hi):              # mirrored onto [-hi, -lo]
        neg = lambda e: api.oo if e is -api.oo else -e
        return _even_definite(f, x, neg(hi), neg(lo), sample, conds)
    zero = api._as_expr(0)                             # lo < 0 < hi
    neg = api.oo if lo is -api.oo else -lo
    return _even_definite(f, x, zero, neg, sample, conds) + _even_definite(f, x, zero, hi, sample, conds)


def _quarter_base(f, x):
    """The quadratic Q of the powers Q^(k/4) (k odd) in f, if all share one; else None."""
    Q = None
    for n in _calls(f) + _pows(f):
        if n.kind == "pow" and n.args[1].is_number() and api.denominator(n.args[1]) == 4 and x in api.free_symbols(n.args[0]):
            b = api.expand(n.args[0])
            if Q is None:
                Q = b
            elif api.expand(b - Q) != 0:
                return None
    if Q is None:
        return None
    co = api.coefficients(Q, x)
    return Q if max(co) == 2 and set(co) <= {0, 1, 2} else None


def _pows(e):
    stack, seen, out = [e], set(), []
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "pow":
            out.append(n)
        stack.extend(n.args)
    return out


def _quartic_root_definite(f, x, lo, hi, sample, conds):
    """int R(x, Q^(1/4)) dx, Q = al (x - x0)^2 + be: on each side of x0, x = x0 + sg sqrt((y^4 - be)/al) with
    y = Q^(1/4) > 0 gives R(y, sqrt(quartic in y)) dy (Gradshteyn-Ryzhik 3.18)."""
    Q = _quarter_base(f, x)
    if Q is None:
        return None
    co = api.coefficients(Q, x)
    zero = api._as_expr(0)
    al, g1, c0 = co[2], co.get(1, zero), co.get(0, zero)
    x0 = api.cancel(-g1 / (2 * al))
    be = api.cancel(c0 - g1 ** 2 / (4 * al))
    x0v = _value(x0, sample).real
    val = lambda e: (float("inf") if e is api.oo else float("-inf") if e is -api.oo else _value(e, sample).real)
    if val(lo) < x0v - 1e-12 < x0v + 1e-12 < val(hi):             # split at the vertex
        a1 = _quartic_root_definite(f, x, lo, x0, sample, conds)
        a2 = _quartic_root_definite(f, x, x0, hi, sample, conds)
        return None if a1 is None or a2 is None else a1 + a2
    sg = 1 if val(lo) >= x0v - 1e-12 else -1
    y = api.symbol("wsCarlsonY")
    w = api.sqrt((y ** 4 - be) / al)
    if _value(al, sample).real < 0:                              # keep the quotient's factors oriented
        w = api.sqrt((be - y ** 4) / -al)

    def replace(n, new):                                         # Q^(k/4) -> y^k, then x -> x0 + sg w
        n = api.rebuild(n, new) if new else n
        if n.kind == "pow" and n.args[1].is_number() and x in api.free_symbols(n.args[0]):
            if api.expand(n.args[0] - Q) == 0 and api.denominator(4 * n.args[1]) == 1:
                return y ** (4 * n.args[1])
        return n
    from .calculus import _walk
    g = _walk(f, replace, {})
    g = api.substitute(g, {x: x0 + sg * w})
    g = g * sg * 2 * y ** 3 / (al * w)                            # dx/dy
    def ylim(e):
        if e is api.oo or e is -api.oo:
            return api.oo
        v = _simp(api.substitute(Q, {x: e}))
        return v if v == 0 else _psqrt(v, sample, quarter=True)
    ylo, yhi = ylim(lo), ylim(hi)
    if (api.oo if yhi is api.oo else None) is None and ylo is not api.oo and _value(yhi, sample).real < _value(ylo, sample).real:
        ylo, yhi, g = yhi, ylo, -g
    elif ylo is api.oo:
        ylo, yhi, g = yhi, ylo, -g
    r, c = _solve(_regular(g, y), y, ylo, yhi, sample)
    if r is None:
        raise _NotElliptic()
    conds.extend(c)
    return r


def _psqrt(e, sample, quarter=False):
    """sqrt(e) (or e^(1/4)) for e > 0 at the sample, with square (fourth-power) factors taken out with the sign
    they have at the sample: sqrt((a - b)^2/4) -> (a - b)/2 when a > b there."""
    q = 4 if quarter else 2
    t = api.factor(api.together(e))
    out, rest = api._as_expr(1), api._as_expr(1)
    for g in (t.args if t.kind == "mul" else [t]):
        k = 1
        if g.kind == "pow" and g.args[1].is_number() and api.denominator(g.args[1]) == 1:
            g, k = g.args[0], int(g.args[1].to_python())
        if api.free_symbols(g) and not _sign_fixed(g, sample):
            rest = rest * g ** k                       # its sign may change on the region: stays inside
            continue
        if api.free_symbols(g) and _value(g, sample).real < 0 and abs(_value(g, sample).imag) < 1e-30 and k % 2 == 0:
            g = -g
        whole, part = (abs(k) // q) * (1 if k > 0 else -1), k - (abs(k) // q) * q * (1 if k > 0 else -1)
        out = out * g ** whole
        rest = rest * g ** part
    return out * (rest ** api.rational(1, q) if rest != 1 else 1)


def _solve(f, x, lo, hi, sample):
    """(value or None, conditions): the direct reduction, and for an even integrand also t = x^2 (a quartic in
    x^2 with complex roots becomes a cubic in t; from 0 it gives the canonical x R_F(1 - x^2, 1 - k^2 x^2, 1)),
    the smaller result."""
    conds, r = [], None
    try:
        r = _definite(f, x, lo, hi, sample, conds)
        if api.leaf_count(r) > _MAX_LEAVES:
            r = None
    except _NotElliptic:
        r = None
    if _even(f, x):
        try:
            c2 = []
            r2 = _even_definite(f, x, lo, hi, sample, c2)
            if api.leaf_count(r2) <= _MAX_LEAVES and (r is None or api.leaf_count(r2) < api.leaf_count(r)):
                r, conds = r2, c2
        except _NotElliptic:
            pass
    return r, conds


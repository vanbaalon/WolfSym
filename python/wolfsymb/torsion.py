"""The pseudo-elliptic test (integration plan E3, step 3): is the third-kind part of int h(x) dx / y elementary,
y^2 = s(x), deg s = 3 or 4, s squarefree with rational coefficients?

After the algebraic Hermite reduction (wolfsymb.elliptic._reduce) the integrand is
    h = alpha0 + alpha1 x [+ alpha2 x^2] + sum_j A_j / q_j,   q_j irreducible over Q, prime to s.
The differential h dx / y has simple poles above the roots of the q_j (and, for a quartic, at the two places
at infinity). Its residue divisor is anti-invariant under y -> -y; the residues are grouped into classes of
Q-proportional values. For a class with representative residue theta (a root of an irreducible factor psi of
the residue polynomial, over K = Q(theta)) the divisor is
    D = sum_i e_i ([u_i, v_i] - [u_i, -v_i]) + e_inf (inf+ - inf-),
with [u, v] the points (c, v(c)), u(c) = 0, in Mumford's form over K (no splitting field is needed).

Liouville's theorem for elliptic function fields (Abel, Chebyshev, Risch, Trager): the integral is elementary
iff every class divisor is torsion in the Jacobian, n D = div f, and the remainder
    h dx / y - sum (theta / n) dlog f
is exact. Torsion: the order of D modulo good primes of degree one of K (the curve's points over F_p, a
Weierstrass model, the group law) is the order of the torsion point when D is torsion (reduction is injective
on torsion for p > 2); two primes with different orders prove that D has infinite order. With an order n
seen at several primes, f = (a + b y) / prod u_i^(n |e_i|) is found by linear algebra over K (a + b y vanishes
to order 2 n |e_i| at [u_i, sgn(e_i) v_i], bounded poles at infinity); none means D is not torsion. Then
(theta / n) log f = (theta / (2 n)) log((a + b y) / (a - b y)) + const, written in real form (log or atan).

Everything here is exact (fractions, a small number field Q[t]/(psi)); the caller verifies the antiderivative
by differentiation.
"""

from __future__ import annotations

import cmath
from fractions import Fraction as Q

from . import api

__all__: list = []


class Undecided(Exception):
    """The test cannot decide (residues outside the supported fields, too large orders, no good primes)."""


# ---------------------------------------------------------------- the number field Q[t]/(m)

class Field:
    def __init__(self, m):
        m = [Q(c) for c in m]
        lc = m[-1]
        self.m = [c / lc for c in m]
        self.d = len(m) - 1
        self.zero = (Q(0),) * self.d
        self.one = (Q(1),) + (Q(0),) * (self.d - 1)
        self._tr = None

    def el(self, c):
        return (Q(c),) + (Q(0),) * (self.d - 1)

    def gen(self):
        if self.d == 1:
            return self.el(-self.m[0])
        return (Q(0), Q(1)) + (Q(0),) * (self.d - 2)

    def add(self, a, b):
        return tuple(p + q for p, q in zip(a, b))

    def sub(self, a, b):
        return tuple(p - q for p, q in zip(a, b))

    def neg(self, a):
        return tuple(-p for p in a)

    def smul(self, c, a):
        return tuple(c * p for p in a)

    def mul(self, a, b):
        d = self.d
        if d == 1:
            return (a[0] * b[0],)
        r = [Q(0)] * (2 * d - 1)
        for i, p in enumerate(a):
            if p:
                for j, q in enumerate(b):
                    if q:
                        r[i + j] += p * q
        m = self.m
        for k in range(2 * d - 2, d - 1, -1):
            c = r[k]
            if c:
                for i in range(d):
                    r[k - d + i] -= c * m[i]
        return tuple(r[:d])

    def iszero(self, a):
        return not any(a)

    def inv(self, a):
        if self.d == 1:
            return (1 / a[0],)
        # extended Euclid in Q[t]: s a + t m = 1
        r0, r1 = _qtrim(list(self.m)), _qtrim(list(a))
        s0, s1 = [Q(0)], [Q(1)]
        while len(r1) > 1 or r1[0] == 0:
            if len(r1) == 1 and r1[0] == 0:
                raise ZeroDivisionError("not invertible")
            q, r = _qdivmod(r0, r1)
            r0, r1 = r1, r
            s0, s1 = s1, _qsub(s0, _qmul(q, s1))
        c = r1[0]
        s = [p / c for p in s1]
        s = _qdivmod(s, list(self.m))[1]
        return tuple(s + [Q(0)] * (self.d - len(s)))

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def power(self, a, k):
        r = self.one
        for _ in range(k):
            r = self.mul(r, a)
        return r

    def trace(self, a):
        if self._tr is None:      # Newton sums of the roots of m: Tr(t^k)
            d, m = self.d, self.m
            p = [Q(d)]
            for k in range(1, d):
                v = -k * m[d - k]
                for i in range(1, k):
                    v -= m[d - i] * p[k - i]
                p.append(v)
            self._tr = p
        return sum((c * t for c, t in zip(a, self._tr)), Q(0))

    def value(self, a, t0):
        return sum((complex(c) * t0 ** k for k, c in enumerate(a)), 0j)

    def modp(self, a, p, tp):
        return sum(_fmod(c, p) * pow(tp, k, p) for k, c in enumerate(a)) % p


def _fmod(c, p):
    c = Q(c)
    if c.denominator % p == 0:
        raise ZeroDivisionError("bad prime")
    return c.numerator * pow(c.denominator, -1, p) % p


# polynomials over Q as lists low -> high

def _qtrim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a or [Q(0)]


def _qsub(a, b):
    n = max(len(a), len(b))
    return _qtrim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])


def _qmul(a, b):
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, p in enumerate(a):
        for j, q in enumerate(b):
            r[i + j] += p * q
    return _qtrim(r)


def _qdivmod(a, b):
    a, b = _qtrim(list(a)), _qtrim(list(b))
    if len(a) < len(b):
        return [Q(0)], a
    q = [Q(0)] * (len(a) - len(b) + 1)
    lb = b[-1]
    a = list(a)
    for k in range(len(a) - len(b), -1, -1):
        c = a[k + len(b) - 1] / lb
        q[k] = c
        if c:
            for i, bi in enumerate(b):
                a[k + i] -= c * bi
    return _qtrim(q), _qtrim(a[:len(b) - 1] or [Q(0)])


# polynomials over a Field as lists of elements, low -> high

class Poly:
    def __init__(self, F):
        self.F = F

    def trim(self, a):
        a = list(a)
        while len(a) > 1 and self.F.iszero(a[-1]):
            a.pop()
        return a or [self.F.zero]

    def const(self, c):
        return [c]

    def fromq(self, a):
        return self.trim([self.F.el(c) for c in a])

    def iszero(self, a):
        return all(self.F.iszero(c) for c in a)

    def deg(self, a):
        a = self.trim(a)
        return -1 if len(a) == 1 and self.F.iszero(a[0]) else len(a) - 1

    def add(self, a, b):
        F = self.F
        n = max(len(a), len(b))
        return self.trim([F.add(a[i] if i < len(a) else F.zero, b[i] if i < len(b) else F.zero) for i in range(n)])

    def sub(self, a, b):
        F = self.F
        n = max(len(a), len(b))
        return self.trim([F.sub(a[i] if i < len(a) else F.zero, b[i] if i < len(b) else F.zero) for i in range(n)])

    def scale(self, c, a):
        return self.trim([self.F.mul(c, p) for p in a])

    def mul(self, a, b):
        F = self.F
        r = [F.zero] * (len(a) + len(b) - 1)
        for i, p in enumerate(a):
            if F.iszero(p):
                continue
            for j, q in enumerate(b):
                if not F.iszero(q):
                    r[i + j] = F.add(r[i + j], F.mul(p, q))
        return self.trim(r)

    def divmod(self, a, b):
        F = self.F
        a, b = self.trim(a), self.trim(b)
        db = self.deg(b)
        if db < 0:
            raise ZeroDivisionError
        if self.deg(a) < db:
            return [F.zero], a
        il = F.inv(b[-1])
        a = list(a)
        q = [F.zero] * (len(a) - db)
        for k in range(len(a) - db - 1, -1, -1):
            c = F.mul(a[k + db], il)
            q[k] = c
            if not F.iszero(c):
                for i in range(db + 1):
                    a[k + i] = F.sub(a[k + i], F.mul(c, b[i]))
        return self.trim(q), self.trim(a[:db] or [F.zero])

    def mod(self, a, b):
        return self.divmod(a, b)[1]

    def monic(self, a):
        a = self.trim(a)
        return self.scale(self.F.inv(a[-1]), a)

    def gcd(self, a, b):
        a, b = self.trim(a), self.trim(b)
        while not self.iszero(b):
            a, b = b, self.mod(a, b)
        return self.monic(a) if not self.iszero(a) else a

    def inverse_mod(self, a, m):
        """a^(-1) mod m (a and m coprime)."""
        r0, r1 = self.trim(m), self.mod(a, m)
        s0, s1 = [self.F.zero], [self.F.one]
        while not self.iszero(r1):
            q, r = self.divmod(r0, r1)
            r0, r1 = r1, r
            s0, s1 = s1, self.sub(s0, self.mul(q, s1))
        if self.deg(r0) != 0:
            raise ZeroDivisionError("not coprime")
        return self.mod(self.scale(self.F.inv(r0[0]), s0), m)

    def deriv(self, a):
        F = self.F
        return self.trim([F.smul(Q(k), c) for k, c in enumerate(a)][1:] or [F.zero])

    def power(self, a, k):
        r = [self.F.one]
        for _ in range(k):
            r = self.mul(r, a)
        return r


# ---------------------------------------------------------------- residues

def _charpoly(rows):
    """The characteristic polynomial (monic, low -> high) of a square rational matrix (Faddeev-LeVerrier)."""
    n = len(rows)
    I = [[Q(int(i == j)) for j in range(n)] for i in range(n)]
    M = [[Q(0)] * n for _ in range(n)]
    c = [Q(0)] * (n + 1)
    c[n] = Q(1)
    for k in range(1, n + 1):
        M = [[sum(rows[i][l] * M[l][j] for l in range(n)) + c[n - k + 1] * I[i][j] for j in range(n)] for i in range(n)]
        AM = [[sum(rows[i][l] * M[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        c[n - k] = -sum(AM[i][i] for i in range(n)) / k
    return c


def _mulmatrix(w, q):
    """The matrix of multiplication by w in Q[x]/(q) (basis 1, x, ..., x^(e-1)); columns are images."""
    e = len(q) - 1
    cols = []
    for j in range(e):
        img = _qdivmod(_qmul(w, [Q(0)] * j + [Q(1)]), q)[1]
        cols.append(img + [Q(0)] * (e - len(img)))
    return [[cols[j][i] for j in range(e)] for i in range(e)]


def _qinvmod(a, m):
    F = Field([0, 1])
    P = Poly(F)
    r = P.inverse_mod(P.fromq(a), P.fromq(m))
    return _qtrim([c[0] for c in r])


def _roots(c):
    """Numerical roots of a polynomial (complex coefficients, low -> high), Aberth-Ehrlich."""
    c = [complex(v) for v in c]
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    n = len(c) - 1
    if n < 1:
        return []
    lc = c[-1]
    c = [v / lc for v in c]
    R = 1 + max(abs(v) for v in c[:-1])
    z = [R * cmath.exp(2j * cmath.pi * (k + 0.25) / n) * 0.9 for k in range(n)]
    f = lambda t: sum(v * t ** k for k, v in enumerate(c))
    df = lambda t: sum(k * v * t ** (k - 1) for k, v in enumerate(c) if k)
    for _ in range(500):
        delta = 0
        for i in range(n):
            fi = f(z[i])
            if fi == 0:
                continue
            ratio = fi / df(z[i]) if df(z[i]) != 0 else fi
            s = sum(1 / (z[i] - z[j]) for j in range(n) if j != i and z[i] != z[j])
            w = ratio / (1 - ratio * s)
            z[i] -= w
            delta = max(delta, abs(w))
        if delta < 1e-15 * R:
            break
    return z


def _factor_q(c, z):
    """Irreducible factors over Q of a rational polynomial (low -> high), monic, as coefficient lists."""
    e = sum((api.rational(v.numerator, v.denominator) * z ** k for k, v in enumerate(c)), api._as_expr(0))
    t = api.factor(e)
    out = []
    for g in (t.args if t.kind == "mul" else [t]):
        if g.kind == "pow" and g.args[1].is_number():
            g = g.args[0]
        if z not in api.free_symbols(g):
            continue
        co = api.coefficients(api.expand(g), z)
        d = max(co)
        lst = [Q(co[k].to_python()) if k in co else Q(0) for k in range(d + 1)]
        out.append([v / lst[-1] for v in lst])
    return out


def _peval(F, a, t):
    r = F.zero
    for c in reversed(a):
        r = F.add(F.mul(r, t), F.el(c) if not isinstance(c, tuple) else c)
    return r


class _Class:
    """A class of Q-proportional residues: K = Q(theta), members (q, g, k) with residue k theta at the points
    [u, v] (v = g / (k theta) mod u), and the residue at inf+ as k_inf theta."""

    def __init__(self, psi):
        self.psi = psi
        self.F = Field(psi)
        self.P = Poly(self.F)
        self.theta = self.F.gen()
        self.members = []          # (k, u, v)
        self.kinf = None           # Fraction or None
        self.sqrt_a4 = None        # element of K


def analyse(s, alphas, extras):
    """The residue classes of h dx / y: s (Fractions, low -> high), alphas {0, 1, 2: Fraction}, extras
    [(A, q)] (Fraction lists). Returns the list of classes; raises Undecided."""
    z = api.symbol("wsTorsionZ")
    h = len(s) - 1
    data = []      # (q, g, residue polynomial factors)
    numeric = []   # (value, source)
    for A, q in extras:
        dq = [Q(k) * c for k, c in enumerate(q)][1:]
        g = _qdivmod(_qmul(A, _qinvmod(dq, q)), q)[1]
        w = _qdivmod(_qmul(_qmul(g, g), _qinvmod(_qdivmod(s, q)[1], q)), q)[1]
        chi = _charpoly(_mulmatrix(w, q))
        R = [Q(0)] * (2 * len(chi) - 1)
        for k, c in enumerate(chi):
            R[2 * k] = c
        data.append((q, g, _factor_q(R, z)))
        for c in _roots(q):
            yc = cmath.sqrt(sum(complex(v) * c ** k for k, v in enumerate(s)))
            r = sum(complex(v) * c ** k for k, v in enumerate(g)) / yc
            numeric.append(r)
    L = Q(0)
    a4 = s[-1]
    if h == 4:
        a3 = s[3]
        L = alphas.get(1, Q(0)) - alphas.get(2, Q(0)) * a3 / (2 * a4)
    # the residue factors: one class per Q-proportionality class of roots
    factors = []
    for q, g, fs in data:
        for psi in fs:
            if psi not in factors and [(-1) ** (len(psi) - 1 - k) * c for k, c in enumerate(psi)] not in factors:
                factors.append(psi)
    if L != 0:
        psi_inf = _factor_q([-(L * L) / a4, Q(0), Q(1)], z)
        for psi in psi_inf:
            if psi not in factors and [(-1) ** (len(psi) - 1 - k) * c for k, c in enumerate(psi)] not in factors:
                factors.append(psi)
        rinf = complex(-L) / cmath.sqrt(complex(a4))
        numeric.append(rinf)
    classes = []
    covered = set()
    for psi in factors:
        if id(psi) in covered:
            continue
        if len(psi) - 1 > 12:
            raise Undecided("residue field of degree > 4")
        C = _Class(psi)
        F, P = C.F, C.P
        t0 = _roots(psi)
        th0 = t0[0]
        # candidate rational multiples k (k > 0) of theta among the numerical residues
        ks = set()
        for r in numeric:
            for tr in t0:
                if abs(tr) < 1e-300:
                    continue
                ratio = r / tr
                if abs(ratio.imag) < 1e-9 * max(1, abs(ratio)):
                    kq = Q(ratio.real).limit_denominator(1000)
                    if kq != 0 and abs(float(kq) - ratio.real) < 1e-9 * max(1, abs(ratio.real)):
                        ks.add(abs(kq))
        th = C.theta
        for k in sorted(ks):
            kth = F.smul(k, th)
            k2t2 = F.mul(kth, kth)
            for q, g, fs in data:
                Pq, Pg, Ps = P.fromq(q), P.fromq(g), P.fromq(s)
                expr = P.sub(P.mul(Pg, Pg), P.scale(k2t2, Ps))
                u = P.gcd(Pq, P.mod(expr, Pq))
                if P.deg(u) > 0:
                    v = P.mod(P.scale(F.inv(kth), Pg), u)
                    C.members.append((k, u, v))
            if L != 0:
                # r_inf = -L / sqrt(a4) = +-k theta: sqrt(a4) = -L / (k theta) when it squares to a4
                for sg in (1, -1):
                    sq = F.smul(-L / (sg * k), F.inv(th))
                    if F.mul(sq, sq) == F.el(a4) and C.kinf is None:
                        C.kinf, C.sqrt_a4 = sg * k, sq
        if not C.members and C.kinf is None:
            continue
        # the factors whose roots are rational multiples of theta are covered by this class
        for psi2 in factors:
            for k in ks:
                for sg in (1, -1):
                    if F.iszero(_peval(F, psi2, F.smul(sg * k, th))):
                        covered.add(id(psi2))
        classes.append(C)
    # every pole accounted for: the members of all classes and conjugates cover each root of each q
    total = sum(len(q) - 1 for q, g, fs in data)
    seen = 0
    for C in classes:
        d = C.F.d
        orbit = d // 2 if _even(C.psi) else d
        seen += orbit * sum(C.P.deg(u) for k, u, v in C.members)
    if seen != total:
        raise Undecided("residues not covered by the classes")
    if L != 0 and not any(C.kinf is not None for C in classes):
        raise Undecided("residue at infinity not covered")
    _check_independent(classes)
    return classes


def _even(psi):
    return all(c == 0 for k, c in enumerate(psi) if (len(psi) - 1 - k) % 2)


def _check_independent(classes):
    """The class representatives (all conjugates, up to sign) must be Q-linearly independent: the class-wise test
    (every class divisor torsion) is exact only then. Two representatives with a rational ratio, or any integer
    relation among all of them (PSLQ at 60 digits; psi of zero trace has sum of its roots = 0), makes the test
    Undecided: with a relation, elementary needs only that differences of conjugate divisors are torsion."""
    reps = []
    for C in classes:
        for r in _roots_hp(C.psi):
            if not any(abs(r + o) < 1e-12 * max(1, abs(r)) or abs(r - o) < 1e-12 * max(1, abs(r)) for o in reps):
                reps.append(r)
    if len(reps) < 2:
        return
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            if abs(reps[j]) < 1e-300:
                continue
            ratio = reps[i] / reps[j]
            if abs(ratio.imag) < 1e-10 * max(1, abs(ratio)):
                kq = Q(float(ratio.real)).limit_denominator(1000)
                if abs(float(kq) - ratio.real) < 1e-10 * max(1, abs(ratio.real)):
                    raise Undecided("Q-dependent residues in different classes")
    if _has_relation(reps):
        raise Undecided("Q-linear relation between the residues")


def _roots_hp(psi, dps=60):
    """The roots of psi (Fractions, low -> high) as mpmath complex numbers at 60 digits (python complex if mpmath is
    missing)."""
    try:
        import mpmath
    except ImportError:  # pragma: no cover
        return _roots(psi)
    with mpmath.workdps(dps):
        co = [mpmath.mpf(c.numerator) / c.denominator for c in reversed(psi)]
        return [complex(r) if False else r for r in mpmath.polyroots(co, maxsteps=500, extraprec=4 * dps)]


def _has_relation(vals, dps=60):
    """Whether integer relations sum m_i v_i = 0 (|m_i| <= 10^3, not all zero) exist among the complex numbers
    (real and imaginary parts together, by the weight pi: a + pi b = 0 for algebraic a, b forces a = b = 0)."""
    try:
        import mpmath
    except ImportError:  # pragma: no cover
        return False
    with mpmath.workdps(dps):
        w = [mpmath.mpf(v.real) + mpmath.pi * mpmath.mpf(v.imag) for v in vals]
        if any(abs(v) < mpmath.mpf(10) ** (-dps // 2) for v in w):
            return False
        try:
            rel = mpmath.pslq(w, tol=mpmath.mpf(10) ** (-(dps - 15)), maxcoeff=1000, maxsteps=20000)
        except Exception:  # noqa: BLE001
            return False
        return rel is not None


# ---------------------------------------------------------------- orders modulo p

def _integer_divisor(C):
    """The class divisor with coprime integer coefficients: ([(e, u, v)], e_inf, scale) with
    D_class = sum k ... = (1 / scale) * D_int."""
    ks = [k for k, u, v in C.members] + ([C.kinf] if C.kinf is not None else [])
    from math import gcd
    den = 1
    for k in ks:
        den = den * k.denominator // gcd(den, k.denominator)
    es = [int(k * den) for k in ks]
    g = 0
    for e in es:
        g = gcd(g, abs(e))
    es = [e // g for e in es]
    scale = Q(den, g)
    mem = [(es[i], u, v) for i, (k, u, v) in enumerate(C.members)]
    einf = es[-1] if C.kinf is not None else 0
    return mem, einf, scale


def _ec_add(P1, P2, A, B, p):
    """The group law on Y^2 = X^3 + A X^2 + B X + C over F_p (None is the origin)."""
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + 2 * A * x1 + B) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - A - x1 - x2) % p
    y3 = (-(y1 + lam * (x3 - x1))) % p
    return (x3, y3)


def _ec_mul(k, P, A, B, p):
    R = None
    if k < 0:
        k, P = -k, (P[0], (-P[1]) % p) if P is not None else None
    while k:
        if k & 1:
            R = _ec_add(R, P, A, B, p)
        P = _ec_add(P, P, A, B, p)
        k >>= 1
    return R


def _primes(lo, hi):
    out = []
    for n in range(lo, hi):
        if n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1)):
            out.append(n)
    return out


def _order_mod_p(C, s, mem, einf, p):
    """The order of the class divisor in the Jacobian over F_p (a degree-one prime of K), or None when p is
    not good for these data."""
    try:
        return _order_mod_p_raw(C, s, mem, einf, p)
    except (ZeroDivisionError, ValueError):
        return None


def _order_mod_p_raw(C, s, mem, einf, p):
    F = C.F
    psi = [_fmod(c, p) for c in C.psi]
    tps = [t for t in range(p) if sum(c * pow(t, k, p) for k, c in enumerate(psi)) % p == 0
           and sum(k * c * pow(t, k - 1, p) for k, c in enumerate(psi) if k) % p != 0]
    if not tps:
        return None
    tp = tps[0]
    sp = [_fmod(c, p) for c in s]
    h = len(s) - 1
    if sp[-1] == 0:
        return None
    ev = lambda poly, t: sum(c * pow(t, k, p) for k, c in enumerate(poly)) % p
    # squarefree mod p: s has distinct roots in the algebraic closure <=> disc != 0; test gcd(s, s') = 1
    if not _coprime_modp(sp, [(k * c) % p for k, c in enumerate(sp)][1:], p):
        return None
    if h == 4:
        roots = [t for t in range(p) if ev(sp, t) == 0]
        if not roots:
            return None
        r = roots[0]
        # Taylor coefficients of s at r: sigma_j
        sig = [0] * 5
        for k, c in enumerate(sp):
            for j in range(k + 1):
                sig[j] = (sig[j] + c * _binom(k, j) * pow(r, k - j, p)) % p
        s1 = sig[1]
        A, B = sig[2] % p, (sig[3] * s1) % p           # Y^2 = X^3 + sig2 X^2 + sig3 sig1 X + sig4 sig1^2

        def to_w(xv, yv):
            if xv is None:                              # inf+-: yv = +-sqrt(a4)
                return (0, (s1 * yv) % p)
            d = (xv - r) % p
            if d == 0:
                return None
            di = pow(d, -1, p)
            return ((s1 * di) % p, (s1 * yv * di * di) % p)
    else:
        a, b, c3 = sp[3], sp[2], sp[1]
        A, B = b % p, (a * c3) % p                      # Y^2 = X^3 + b X^2 + a c X + a^2 d

        def to_w(xv, yv):
            return ((a * xv) % p, (a * yv) % p)
    total = None
    allx = set()
    try:
        for e, u, v in mem:
            up = [F.modp(c, p, tp) for c in u]
            vp = [F.modp(c, p, tp) for c in v]
            if up[-1] == 0:
                return None
            xs = [t for t in range(p) if ev(up, t) == 0]
            if len(xs) != len(up) - 1:
                return None                              # not split into distinct linear factors
            for xv in xs:
                if xv in allx or ev(sp, xv) == 0:
                    return None
                allx.add(xv)
                yv = ev(vp, xv)
                if (yv * yv - ev(sp, xv)) % p:
                    return None
                Pt = to_w(xv, yv)
                if Pt is None:
                    return None
                Pm = (Pt[0], (-Pt[1]) % p)
                total = _ec_add(total, _ec_mul(e, Pt, A, B, p), A, B, p)
                total = _ec_add(total, _ec_mul(-e, Pm, A, B, p), A, B, p)
        if einf:
            sq = F.modp(C.sqrt_a4, p, tp)
            Pp, Pm = to_w(None, sq), to_w(None, (-sq) % p)
            total = _ec_add(total, _ec_mul(einf, Pp, A, B, p), A, B, p)
            total = _ec_add(total, _ec_mul(-einf, Pm, A, B, p), A, B, p)
    except ZeroDivisionError:
        return None
    n, R = 1, total
    while R is not None:
        R = _ec_add(R, total, A, B, p)
        n += 1
        if n > 2 * p + 10:
            return None
    return n


def _binom(n, k):
    from math import comb
    return comb(n, k)


def _coprime_modp(a, b, p):
    def trim(x):
        x = [c % p for c in x]
        while len(x) > 1 and x[-1] == 0:
            x.pop()
        return x
    a, b = trim(a), trim(b)
    while not (len(b) == 1 and b[0] == 0):
        # a mod b
        a = list(a)
        il = pow(b[-1], -1, p)
        while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
            c = a[-1] * il % p
            sh = len(a) - len(b)
            for i, bi in enumerate(b):
                a[sh + i] = (a[sh + i] - c * bi) % p
            a = trim(a)
            if len(a) < len(b):
                break
        a, b = b, a
    return len(a) == 1 and a[0] != 0


def torsion_order(C, s, primes=4):
    """(n, mem, einf, scale): the order seen modulo good primes, or (None, ...) when two primes disagree
    (the divisor has infinite order); Undecided without enough good primes."""
    mem, einf, scale = _integer_divisor(C)
    orders = []
    for p in _primes(5, 1500):
        n = _order_mod_p(C, s, mem, einf, p)
        if n is None:
            continue
        if orders and n != orders[0]:
            return None, mem, einf, scale
        orders.append(n)
        if len(orders) >= primes:
            return n, mem, einf, scale
    raise Undecided("not enough good primes")


# ---------------------------------------------------------------- the function with divisor n D

def _nullspace(F, rows, ncols):
    """A basis of the nullspace of a matrix over F (rows of elements)."""
    rows = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(rows)) if not F.iszero(rows[i][c])), None)
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        il = F.inv(rows[r][c])
        rows[r] = [F.mul(il, v) for v in rows[r]]
        for i in range(len(rows)):
            if i != r and not F.iszero(rows[i][c]):
                f = rows[i][c]
                rows[i] = [F.sub(a, F.mul(f, b)) for a, b in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
        if r == len(rows):
            break
    free = [c for c in range(ncols) if c not in piv]
    out = []
    for fc in free:
        vec = [F.zero] * ncols
        vec[fc] = F.one
        for i, pc in enumerate(piv):
            vec[pc] = F.neg(rows[i][fc])
        out.append(vec)
    return out


def _sqrt_lift(P, s, v, u, M):
    """Y with Y^2 = s mod u^M and Y = v mod u (Newton's iteration)."""
    Y, k = v, 1
    while k < M:
        k = min(2 * k, M)
        mod = P.power(u, k)
        inv = P.inverse_mod(P.scale(P.F.el(2), Y), mod)
        Y = P.mod(P.add(Y, P.mul(P.mod(P.sub(s, P.mul(Y, Y)), mod), inv)), mod)
    return Y


def construct(C, s, n, mem, einf):
    """(a, b) over K with div((a + b y) / prod u^(n|e|)) = n D, or None."""
    F, P = C.F, C.P
    h = len(s) - 1
    Ps = P.fromq(s)
    S = sum(abs(e) * P.deg(u) for e, u, v in mem)
    if h == 3:
        da, db = n * S, n * S - 2
        Np = Nm = None
    else:
        Np, Nm = n * (S - einf), n * (S + einf)
        da = max(Np, Nm)
        db = da - 2
    if da < 0 or db < -1 or 2 * da > 200:
        raise Undecided("order too large for the construction")
    ncols = (da + 1) + (db + 1)
    rows = []
    for e, u, v in mem:
        M = 2 * n * abs(e)
        U = P.power(u, M)
        Y = _sqrt_lift(P, Ps, v if e > 0 else P.scale(F.el(-1), v), u, M)
        dU = P.deg(U)
        cols = []
        xj = [F.one]
        for j in range(da + 1):
            r = P.mod(xj, U)
            cols.append(r + [F.zero] * (dU - len(r)))
            xj = [F.zero] + xj
        xj = [F.one]
        for j in range(db + 1):
            r = P.mod(P.mul(xj, Y), U)
            cols.append(r + [F.zero] * (dU - len(r)))
            xj = [F.zero] + xj
        for i in range(dU):
            rows.append([col[i] for col in cols])
    if h == 4 and einf:
        # y_+ = sqrt(a4) x^2 sum beta_k x^-k: the Laurent coefficients of a +- b y_+ above Np / Nm vanish
        a4 = s[-1]
        K = da + 3 - min(Np, Nm) + 2
        beta = _sqrt_series([c / a4 for c in reversed(s)], K)      # 1 + (a3/a4) t + ... with t = 1/x
        sq = C.sqrt_a4
        for sign, Nb in ((1, Np), (-1, Nm)):
            for l in range(Nb + 1, da + 1):
                row = []
                for j in range(da + 1):
                    row.append(F.one if j == l else F.zero)
                for j in range(db + 1):
                    k = j + 2 - l                                     # x^(j + 2 - k) = x^l
                    c = beta[k] if 0 <= k < len(beta) else Q(0)
                    row.append(F.smul(sign * c, sq))
                rows.append(row)
    ns = _nullspace(F, rows, ncols)
    if not ns:
        return None
    vec = ns[0]
    a = P.trim(vec[:da + 1])
    b = P.trim(vec[da + 1:])
    if P.iszero(b):
        return None
    return a, b


def _sqrt_series(c, K):
    """The first K coefficients of sqrt(c0 + c1 t + ...), c0 = 1."""
    out = [Q(1)]
    for k in range(1, K):
        ck = c[k] if k < len(c) else Q(0)
        v = ck - sum(out[i] * out[k - i] for i in range(1, k))
        out.append(v / 2)
    return out


# ---------------------------------------------------------------- the decision and the logarithmic part

def logarithmic_part(s, alphas, extras):
    """The pseudo-elliptic decomposition of int h dx / y (see the module docstring).
    Returns a list of (C, n, scale, a, b) for the torsion classes, or raises NotTorsion(class) when a class
    divisor has infinite order, or Undecided."""
    classes = analyse(s, alphas, extras)
    out = []
    for C in classes:
        n, mem, einf, scale = torsion_order(C, s)
        if n is None:
            raise NotTorsion(C)
        ab = construct(C, s, n, mem, einf)
        if ab is None:
            raise NotTorsion(C)
        out.append((C, n, scale, ab[0], ab[1]))
    return out


class NotTorsion(Exception):
    pass


def log_derivative(C, n, scale, a, b, s, qall):
    """sum over the conjugate classes of (theta / scale) (1 / n) dlog f, as H(x) / qall(x) dx / y: H (Fractions)."""
    F, P = C.F, C.P
    Ps = P.fromq(s)
    da, db = P.deriv(a), P.deriv(b)
    num = P.add(P.mul(Ps, P.sub(P.mul(a, db), P.mul(da, b))), P.scale(F.smul(Q(1, 2), F.one), P.mul(P.mul(a, b), P.deriv(Ps))))
    den = P.sub(P.mul(a, a), P.mul(P.mul(b, b), Ps))
    # (theta / scale) / n * (1/2) * 2 num / den = theta num / (scale n den)
    coef = F.smul(1 / (scale * n), C.theta)
    top = P.scale(coef, P.mul(num, P.fromq(qall)))
    quo, rem = P.divmod(top, den)
    if not P.iszero(rem):
        raise Undecided("the logarithmic derivative has unexpected poles")
    half = Q(1, 2) if _even(C.psi) else Q(1)
    return _qtrim([half * F.trace(c) for c in quo])


# ---------------------------------------------------------------- reconstruction in a parameter

def rational_fit(ts, vs, extra=2):
    """The rational function p/q of least total degree with p(t_i) = v_i q(t_i) at all the points (Fractions), the
    system having at least `extra` more equations than unknowns so the fit is verified: (p, q) as coefficient
    lists low -> high with gcd 1 and q normalised to q(t_0) > 0 integer coefficients... (Fractions); None when
    no fit of total degree <= len(ts) - extra - 2 exists."""
    n = len(ts)
    ts = [Q(t) for t in ts]
    vs = [Q(v) for v in vs]
    if all(v == vs[0] for v in vs):
        return [vs[0]], [Q(1)]
    for tot in range(0, n - extra - 1):
        for dq in range(0, tot + 1):
            dp = tot - dq
            nun = dp + dq + 2
            if nun > n - extra:
                continue
            rows = []
            for t, v in zip(ts, vs):
                rows.append([t ** j for j in range(dp + 1)] + [-v * t ** j for j in range(dq + 1)])
            ns = _qnullspace(rows, nun)
            if len(ns) != 1:
                continue
            vec = ns[0]
            p, q = _qtrim(list(vec[:dp + 1])), _qtrim(list(vec[dp + 1:]))
            if q == [0]:
                continue
            g = _qgcd(p, q)
            if len(g) > 1:
                p, q = _qdivmod(p, g)[0], _qdivmod(q, g)[0]
            lead = q[-1]
            return [c / lead for c in p], [c / lead for c in q]
    return None


def _qgcd(a, b):
    a, b = _qtrim(list(a)), _qtrim(list(b))
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, _qdivmod(a, b)[1]
    return [c / a[-1] for c in a]


def _qnullspace(rows, ncols):
    """A basis of the rational nullspace of a matrix (rows of Fractions)."""
    rows = [list(r) for r in rows]
    piv, r = [], 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        il = 1 / rows[r][c]
        rows[r] = [il * v for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
        if r == len(rows):
            break
    out = []
    for fc in [c for c in range(ncols) if c not in piv]:
        vec = [Q(0)] * ncols
        vec[fc] = Q(1)
        for i, pc in enumerate(piv):
            vec[pc] = -rows[i][fc]
        out.append(vec)
    return out

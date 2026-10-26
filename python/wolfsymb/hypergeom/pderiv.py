"""Mixed and directional parameter derivatives of q+1Fq beyond the unit disk (gap 2 of the HG4 follow-ups).

Inside the disk the C++ evaluator sums Arb's parameter power series (polarization for mixed orders,
cpp/hypergeom/derivative.cpp); beyond it Arb has no method. Here the parameters move with auxiliary variables,
x_i(t) = x0_i + sum_l V_il t_l (t = (t_1, .., t_s)), and the Taylor coefficients G_beta(z) = [t^beta] F(x(t); z) for
the multi-indices beta <= alpha (componentwise) are continued together:

- L(t) = theta prod_j (theta + b_j(t) - 1) - z prod_i (theta + a_i(t)) is polynomial in t (each parameter enters
  linearly), L(t) = sum_gamma t^gamma L_gamma, and [t^beta] of L(t) F(x(t)) = 0 gives
      sum_(gamma <= beta) L_gamma G_(beta - gamma) = 0,
  a block lower-triangular system: L_0 G_beta = -sum_(0 < gamma <= beta) L_gamma G_(beta - gamma). The theta^r
  coefficient of L(t) is 1 - z for every t, so the L_gamma (gamma != 0) have theta-order < r and the vector
  Y = (theta^m G_beta)_(beta <= alpha, m < r) satisfies the first-order system dY/dz = N(z) Y / (z (1 - z)) with
  polynomial N of degree <= 2 (rank r * prod (alpha_l + 1));
- the initial vector at z0 (on the ray of z, |z0| <= 1/2) comes from the certified evaluator inside the disk:
  mixed derivatives as derivative nodes (theta^m by exact differentiation of the nodes), directional series as
  Arb's parameter power series of pFq(a + m + alpha t; b + m + beta t; z0) times the exact Pochhammer jets;
- the system is transported by the certified Pfaffian transport of cpp/holonomic (one variable: Taylor steps with
  majorant tail bounds) along the principal path (z on the cut z > 1: below 1, the head's convention), and the
  entry (alpha, 0) is read off: d^alpha F = alpha! G_alpha.

Every number is a ball (trust numerically_enclosed); the working precision is raised until the requested accuracy.
Mixed derivatives (any orders in any upper and lower parameters), directional derivatives (any direction, the
coefficients of the eps-expansion of F(a0 + alpha eps; b0 + beta eps; z) beyond the disk) and z-derivatives up to
order q (from the theta-components) are covered; exact rational parameters and a Gaussian-rational z != 0, 1.
"""

from __future__ import annotations

import math
from fractions import Fraction
from itertools import product as _iproduct

from .. import _core, api
from ..api import number
from ..errors import NoCertifiedMethod, ParameterPole, UnsupportedDomainError
from .continuation import BallMatrix, CBall, QQi, _as_expr, qqi

__all__ = ["pfq_derivative_box", "pfq_mixed_derivative", "pfq_directional_series"]


def _fr(x) -> Fraction:
    """A real rational parameter (int, Fraction or an exact number expression) as a Fraction."""
    if isinstance(x, (int, Fraction)):
        return Fraction(x)
    q = qqi(_as_expr(x))
    if q is None or q.im != 0:
        raise UnsupportedDomainError(f"exact real rational parameters are needed, got {x!r}")
    return q.re


# ============================================================================================== polynomials in t

def _box(alpha):
    return list(_iproduct(*[range(k + 1) for k in alpha]))


def _tp_mul(p, q, alpha):
    """Product of truncated polynomials in t ({multi-index: Fraction}), kept on the box beta <= alpha."""
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(x + y for x, y in zip(e1, e2))
            if all(x <= a for x, a in zip(e, alpha)):
                out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c != 0}


def _theta_poly(shifts, alpha, lead_theta: bool):
    """prod_k (theta + c_k(t)) (times theta when lead_theta) as a list over theta-degrees of t-polynomials."""
    s = len(alpha)
    zero = (0,) * s
    P = [{zero: Fraction(1)}]
    if lead_theta:
        P = [{}, {zero: Fraction(1)}]
    for c in shifts:
        R = [dict() for _ in range(len(P) + 1)]
        for k, coef in enumerate(P):
            for e, v in coef.items():
                R[k + 1][e] = R[k + 1].get(e, 0) + v
            prod = _tp_mul(coef, c, alpha)
            for e, v in prod.items():
                R[k][e] = R[k].get(e, 0) + v
        P = [{e: v for e, v in d.items() if v != 0} for d in R]
    return P


def _param_poly(x0, row, s):
    """x0 + sum_l row[l] t_l as a t-polynomial."""
    zero = (0,) * s
    p = {zero: Fraction(x0)} if x0 != 0 else {}
    for l, v in enumerate(row):
        if v:
            e = tuple(1 if j == l else 0 for j in range(s))
            p[e] = p.get(e, 0) + Fraction(v)
    return p


# ============================================================================================== the system

def _system(a, b, V, alpha):
    """The numeric one-variable Pfaffian system (core dict) of Y = (theta^m G_beta), its index map, rank r."""
    p, q = len(a), len(b)
    r = p
    s = len(alpha)
    av = [_param_poly(a[i], V[i], s) for i in range(p)]
    bv = [_param_poly(b[j] - 1, V[p + j], s) for j in range(q)]
    P0 = _theta_poly(bv, alpha, True)              # theta prod (theta + b_j - 1): degree r
    P1 = _theta_poly(av, alpha, False)             # prod (theta + a_i): degree r
    box = _box(alpha)
    idx = {(beta, m): k for k, (beta, m) in enumerate((beta, m) for beta in box for m in range(r))}
    n = len(idx)
    N = [[[] for _ in range(n)] for _ in range(n)]   # N[row][col]: list of (power of z, Fraction)

    def add(row, col, power, c):
        if c != 0:
            N[row][col].append((power, Fraction(c)))
    for beta in box:
        for m in range(r - 1):
            add(idx[(beta, m)], idx[(beta, m + 1)], 0, 1)
            add(idx[(beta, m)], idx[(beta, m + 1)], 1, -1)
        row = idx[(beta, r - 1)]
        for gamma in box:
            if not all(g <= bb for g, bb in zip(gamma, beta)):
                continue
            src = tuple(bb - g for bb, g in zip(beta, gamma))
            for m in range(r):
                c0 = P0[m].get(gamma, Fraction(0)) if m < len(P0) else Fraction(0)
                c1 = P1[m].get(gamma, Fraction(0)) if m < len(P1) else Fraction(0)
                # -(p0 - z p1) Y_(beta - gamma, m)
                add(row, idx[(src, m)], 0, -c0)
                add(row, idx[(src, m)], 1, c1)
    rat = lambda c: api.rational(c.numerator, c.denominator)    # noqa: E731

    def mp(entries):
        acc = {}
        for pw, c in entries:
            acc[pw] = acc.get(pw, 0) + c
        return [([pw], rat(c)) for pw, c in sorted(acc.items()) if c != 0]
    core = {"nvars": 1, "rank": n, "den": [([1], number(1)), ([2], number(-1))],
            "num": [[mp(N[i][j]) for i in range(n) for j in range(n)]]}
    return core, idx, r, box


# ============================================================================================== initial data

def _stirling2(m):
    S = [[0] * (m + 1) for _ in range(m + 1)]
    S[0][0] = 1
    for i in range(1, m + 1):
        for k in range(1, i + 1):
            S[i][k] = k * S[i - 1][k] + S[i - 1][k - 1]
    return S


def _initial_mixed(a, b, slots, alpha, z0, r, box, digits):
    """theta^m [t^beta] F at z0 for the mixed case: [t^beta] F = d^beta F / beta! (derivative nodes)."""
    from .epsilon import _derivative_node
    from .continuation import hyper_spec
    zs = api.symbol("zPderiv")
    spec = hyper_spec(([api.rational(x.numerator, x.denominator) for x in a],
                       [api.rational(x.numerator, x.denominator) for x in b]))
    out = {}
    for beta in box:
        mu, nu = [0] * len(a), [0] * len(b)
        for (side, i), k in zip(slots, beta):
            (mu if side == "a" else nu)[i] += k
        f = _derivative_node(spec, mu, nu, zs) if any(beta) else api.hypergeometricPFQ(list(spec.a), list(spec.b), zs)
        fact = math.prod(math.factorial(k) for k in beta)
        for m in range(r):
            v = api.substitute(f, {zs: z0.expr()})
            out[(beta, m)] = _ball_of(v, digits) * CBall(Fraction(1, fact))
            if m < r - 1:
                f = api.expand(zs * api.diff(f, zs))
    return out


def _ball_of(e, digits):
    from .planner import ball_to_cball
    q = qqi(e)
    if q is not None:
        return CBall(q.re, q.im)
    return ball_to_cball(api.evaluate(e, backend="arb", digits=digits))


def _poch_tseries(x0: Fraction, al: Fraction, m: int, K: int) -> list:
    """Coefficients (t^0..t^K) of (x0 + al t)_m."""
    c = [Fraction(0)] * (K + 1)
    c[0] = Fraction(1)
    for i in range(m):
        new = [Fraction(0)] * (K + 1)
        for k in range(K + 1):
            new[k] += c[k] * (x0 + i)
            if k + 1 <= K:
                new[k + 1] += c[k] * al
        c = new
    return c


def _tinv(c: list, K: int) -> list:
    if c[0] == 0:
        raise ParameterPole("a lower parameter reaches a non-positive integer in the derivative jet")
    out = [Fraction(0)] * (K + 1)
    out[0] = 1 / c[0]
    for k in range(1, K + 1):
        out[k] = -sum(c[j] * out[k - j] for j in range(1, k + 1)) / c[0]
    return out


def _initial_directional(a, b, v, K, z0, r, digits):
    """theta^m [t^k] F(a + v_a t; b + v_b t; z0), k <= K, from Arb's parameter power series of the derivatives
    D^m F = prod (a)_m / prod (b)_m pFq(a + m; b + m; z0) (exact Pochhammer jets)."""
    p = len(a)
    fr = lambda x: api.rational(x.numerator, x.denominator)    # noqa: E731
    Dm = []
    for m in range(r):
        am = [x + m for x in a]
        bm = [x + m for x in b]
        _, dumps = _core.hyp_parameter_series([fr(x) for x in am], [fr(x) for x in v[:p]], [fr(x) for x in bm],
                                              [fr(x) for x in v[p:]], z0.expr(), number(0), [-1] * len(b), -1,
                                              K + 1, digits, False)
        S = [CBall.from_dump(d) for d in dumps][:K + 1]
        num = [Fraction(1)] + [Fraction(0)] * K
        for x, al in zip(a, v[:p]):
            num = _tmul(num, _poch_tseries(x, al, m, K), K)
        den = [Fraction(1)] + [Fraction(0)] * K
        for x, al in zip(b, v[p:]):
            den = _tmul(den, _poch_tseries(x, al, m, K), K)
        coef = _tmul(num, _tinv(den, K), K)
        Dm.append([sum((S[j] * CBall(coef[k - j]) for j in range(k + 1)), CBall(0)) for k in range(K + 1)])
    S2 = _stirling2(r)
    out = {}
    zb = CBall(z0.re, z0.im)
    zp = [CBall(1)]
    for _ in range(r):
        zp.append(zp[-1] * zb)
    for k in range(K + 1):
        for m in range(r):
            out[((k,), m)] = sum((Dm[j][k] * zp[j] * CBall(S2[m][j]) for j in range(m + 1)), CBall(0))
    return out


def _tmul(p, q, K):
    out = [Fraction(0)] * (K + 1)
    for i, x in enumerate(p):
        if x == 0:
            continue
        for j in range(K + 1 - i):
            out[i + j] += x * q[j]
    return out


# ============================================================================================== transport

def _check(a, b, z):
    if len(a) != len(b) + 1:
        raise UnsupportedDomainError("the derivative system beyond the disk is for q+1Fq")
    for x in list(a) + list(b):
        if not isinstance(x, Fraction):
            raise UnsupportedDomainError("exact rational parameters are needed")
    for y in b:
        if y.denominator == 1 and y <= 0:
            raise ParameterPole(f"pFq has a pole at the lower parameter {y}")
    if z is None:
        raise UnsupportedDomainError("an exact Gaussian-rational z is needed")
    if z == QQi(0) or z == QQi(1):
        raise UnsupportedDomainError("z = 0 or 1: a singular point of the system")


def _path(z: QQi):
    """Start z0 on the ray of z with |z0| <= 1/2, then the principal path (below 1 when z is on the cut)."""
    az = math.hypot(float(z.re), float(z.im))
    n = max(1, math.ceil(2 * az))
    z0 = QQi(z.re / n, z.im / n)
    pts = [z0]
    if z.im == 0 and z.re > 1:
        pts.append(QQi(Fraction(1), Fraction(-1, 2)))
    if z0 != z:
        pts.append(z)
    return pts


def pfq_derivative_box(a, b, z, V, alpha, digits: int = 30, init=None, want=None):
    """Certified Y_beta,m = theta^m [t^beta] F(x0 + V t; z) for all beta <= alpha, m < r at z (q+1Fq, principal
    branch). ``V``: (p + q) x s matrix of rationals (rows: the parameters, upper then lower); ``init``: "mixed" (V
    selects one parameter per t_l) or "directional" (s = 1); ``want``: the entries (beta, m) that must reach
    ``digits`` (default: (alpha, 0)). Returns {(beta, m): CBall}."""
    a = [_fr(x) for x in a]
    b = [_fr(x) for x in b]
    zq = z if isinstance(z, QQi) else qqi(_as_expr(z))
    _check(a, b, zq)
    alpha = tuple(int(k) for k in alpha)
    core, idx, r, box = _system(a, b, V, alpha)
    pts = _path(zq)
    z0 = pts[0]
    want = want or [(alpha, 0)]
    if z0 == zq:
        raise UnsupportedDomainError("|z| < 1/2: use the series (the C++ evaluator)")
    dT, dS = digits + 10, digits + 15
    out = None
    for _ in range(5):
        if init == "directional":
            Y0 = _initial_directional(a, b, [row[0] for row in V], alpha[0], z0, r, dS)
        else:
            slots = []
            for l in range(len(alpha)):
                col = [row[l] for row in V]
                i = next(k for k, v in enumerate(col) if v)
                slots.append(("a", i) if i < len(a) else ("b", i - len(a)))
            Y0 = _initial_mixed(a, b, slots, alpha, z0, r, box, dS)
        res = _core.holo_pfaffian_transport(core, [[p.expr()] for p in pts], None, dT, 1 << 17, 0.5)
        T = BallMatrix.from_core(res)
        n = len(idx)
        vec = [Y0[k] for k in sorted(idx, key=lambda k: idx[k])]
        out = {}
        for key in idx:
            i = idx[key]
            out[key] = sum((T[i, j] * vec[j] for j in range(n)), CBall(0))
        accs = [out[w].accuracy_digits() for w in want]
        if all(acc >= digits for acc in accs) or all(out[w].contains_zero() and out[w].radius_exact
                                                     < Fraction(1, 10 ** digits) for w in want):
            break
        worst = min(accs)
        loss = int(digits - worst) + 10 if math.isfinite(worst) else digits
        dT += loss
        dS += loss
    else:
        raise NoCertifiedMethod("the derivative system did not reach the requested accuracy")
    return out


def pfq_mixed_derivative(a, b, z, mu, nu, digits: int = 30, kz: int = 0) -> CBall:
    """Certified d^mu/da^mu d^nu/db^nu (d/dz)^kz pFq(a; b; z) for q+1Fq at |z| >= 1/2 (principal branch; any
    mixed orders; kz <= q from the theta-components)."""
    a = [_fr(x) for x in a]
    b = [_fr(x) for x in b]
    orders = list(mu) + list(nu)
    sel = [i for i, k in enumerate(orders) if k]
    if not sel:
        raise UnsupportedDomainError("no parameter derivative")
    r = len(a)
    if kz >= r:
        raise UnsupportedDomainError(f"d^{kz}/dz^{kz} beyond order {r - 1}: differentiate the expression first")
    V = [[1 if i == j else 0 for j in sel] for i in range(len(orders))]
    alpha = tuple(orders[i] for i in sel)
    want = [(alpha, m) for m in range(kz + 1)]
    Y = pfq_derivative_box(a, b, z, V, alpha, digits + 2 * kz, init="mixed", want=want)
    fact = math.prod(math.factorial(k) for k in alpha)
    if kz == 0:
        return Y[(alpha, 0)] * CBall(fact)
    # z^k D^k = theta (theta - 1) ... (theta - k + 1) = sum_j s(k, j) theta^j (signed Stirling numbers, first kind)
    s = [[0] * (kz + 1) for _ in range(kz + 1)]
    s[0][0] = 1
    for n in range(1, kz + 1):
        for j in range(1, n + 1):
            s[n][j] = s[n - 1][j - 1] - (n - 1) * s[n - 1][j]
    zq = z if isinstance(z, QQi) else qqi(_as_expr(z))
    tot = sum((Y[(alpha, j)] * CBall(s[kz][j]) for j in range(kz + 1)), CBall(0))
    zinv = QQi(1) / zq
    zk = CBall(1)
    for _ in range(kz):
        zk = zk * CBall(zinv.re, zinv.im)
    return tot * zk * CBall(fact)


def pfq_directional_series(a, b, z, direction, order: int, digits: int = 30) -> list:
    """Certified Taylor coefficients [t^k] pFq(a + v_a t; b + v_b t; z), k = 0..order, for q+1Fq at |z| >= 1/2
    (principal branch): the eps-expansion of F(a0 + alpha eps; b0 + beta eps; z) beyond the unit disk. ``direction``:
    the rationals (v_a.., v_b..)."""
    a = [_fr(x) for x in a]
    b = [_fr(x) for x in b]
    v = [_fr(x) for x in direction]
    if len(v) != len(a) + len(b):
        raise UnsupportedDomainError("the direction needs one entry per parameter")
    for y, w in zip(b, v[len(a):]):
        if w and (y + w * 0).denominator == 1 and y <= 0:
            raise ParameterPole("a lower parameter at a non-positive integer (eps-poles): not continued here")
    K = int(order)
    V = [[x] for x in v]
    want = [((k,), 0) for k in range(K + 1)]
    Y = pfq_derivative_box(a, b, z, V, (K,), digits, init="directional", want=want)
    return [Y[((k,), 0)] for k in range(K + 1)]

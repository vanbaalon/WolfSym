"""Values of multivariate Horn functions at points of singular components that do not pass through the origin
(HG5 follow-up: Appell F1/F2/F3 on x = 1, y = 1, F2 on x + y = 1, F4 on the conic (1 - x - y)^2 = 4 x y, ...).

At a point P of a component f = 0 the principal value is the limit of the principal germ along a straight segment
Q -> P that meets the locus only at P (Q on the radial path s P, s < 1, or below the real point on a cut, the side
of ``appell.below_path``). Method (certified):

1. the theta-vector Y(Q) by the certified Pfaffian transport from the series (multi.py);
2. the system restricted to the line z(u) = Q + u (P - Q): dY/du = N(u)/d(u) Y with polynomial N, d (exact
   Gaussian rationals); F(z(u)) = e_0 Y. Cyclic vector: f^(k) = w_k Y with w_0 = e_0, w_(k+1) = w_k' + w_k A; with
   w_k = u_k / d^k the rows u_(k+1) = u_k' d - k d' u_k + u_k N are polynomial, and the first linear dependence
   sum c_k d^(m-k) u_k = 0 (polynomial c_k by Cramer, checked exactly, common factors removed) is a scalar ODE
   sum c_k f^(k) = 0 for f(u) = F(z(u)) (every solution of the scalar ODE is e_0 Y for a solution Y of the system);
3. the initial jet f^(k)(0) = w_k(0) Y(Q) and the certified connection (cpp/holonomic) from u = 0 to the canonical
   Frobenius basis of the scalar ODE at u = 1 (exponents identified exactly from the residue matrix of the
   restricted system, R = N(1)/d'(1));
4. the limit F(P) = sum of the coefficients of the basis elements u^0 (no logarithm), provided every other local
   exponent has positive real part (then those elements vanish at u = 1). Otherwise NoCertifiedMethod (the value
   is infinite or the vanishing of the singular coefficients cannot be decided numerically).

The value is a certified ball (trust numerically_enclosed). Apparent singularities of the scalar ODE (zeros of c_m
that are not singular for the system: the solutions are analytic there) are passed around by a detour.
"""

from __future__ import annotations

import math
import random
from fractions import Fraction

from .. import api
from ..errors import BranchRequired, NoCertifiedMethod, NumericalPrecisionError, UnsupportedDomainError
from .continuation import (CBall, LinearODE, QQi, _cnum, _connect, _is0, _roots_exact, _simp, qqi)

__all__ = ["component_limit", "line_ode"]

_Z = QQi(0)
_ONE = QQi(1)


# ============================================================================================== polynomials over Q(i)

def _trim(p):
    p = list(p)
    while p and p[-1] == _Z:
        p.pop()
    return p


def _add(p, q):
    n = max(len(p), len(q))
    return _trim([(p[i] if i < len(p) else _Z) + (q[i] if i < len(q) else _Z) for i in range(n)])


def _scal(c, p):
    c = qqi(c)
    return _trim([c * x for x in p])


def _mul(p, q):
    if not p or not q:
        return []
    r = [_Z] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x == _Z:
            continue
        for j, y in enumerate(q):
            r[i + j] = r[i + j] + x * y
    return _trim(r)


def _der(p):
    return _trim([p[i] * i for i in range(1, len(p))])


def _ev(p, x):
    acc = _Z
    for c in reversed(p):
        acc = acc * x + c
    return acc


def _pow(p, k):
    out = [_ONE]
    for _ in range(k):
        out = _mul(out, p)
    return out


def _divmod(p, q):
    p = list(p)
    q = _trim(q)
    if not q:
        raise ZeroDivisionError
    out = [_Z] * max(0, len(p) - len(q) + 1)
    lc = q[-1]
    while len(_trim(p)) >= len(q):
        p = _trim(p)
        k = len(p) - len(q)
        c = p[-1] / lc
        out[k] = c
        for i, x in enumerate(q):
            p[i + k] = p[i + k] - c * x
        p = _trim(p)
        if not p:
            break
    return _trim(out), _trim(p)


def _gcd(p, q):
    p, q = _trim(p), _trim(q)
    while q:
        _, r = _divmod(p, q)
        p, q = q, r
    if not p:
        return []
    return _scal(_ONE / p[-1], p)


def _det(M):
    """Determinant of a small square matrix of polynomials (cofactor expansion)."""
    n = len(M)
    if n == 0:
        return [_ONE]
    if n == 1:
        return M[0][0]
    out = []
    for j in range(n):
        if not M[0][j]:
            continue
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        t = _mul(M[0][j], _det(minor))
        out = _add(out, t if j % 2 == 0 else _scal(-1, t))
    return out


def _restrict_mpoly(terms, Q, D):
    """sum c z^e restricted to z = Q + u D as a polynomial in u."""
    out = []
    lines = [[q, dd] for q, dd in zip(Q, D)]
    for exps, c in terms:
        cq = qqi(c)
        if cq is None:
            raise NoCertifiedMethod("the Pfaffian system has non-rational coefficients: the limit on the singular "
                                    "locus needs exact Gaussian-rational parameters")
        t = [cq]
        for lin, e in zip(lines, exps):
            t = _mul(t, _pow(_trim(lin), int(e)))
        out = _add(out, t)
    return out


# ============================================================================================== the line ODE

def line_ode(ns, Q, P):
    """The restricted system and the scalar ODE of f(u) = F(Q + u (P - Q)) (see the module docstring).
    Returns dict(d, N, rows (u_k), order m, coeffs c_k (polynomials over Q(i)))."""
    r = ns.rank
    Dv = [p - q for p, q in zip(P, Q)]
    core = ns.core
    d = _restrict_mpoly(core["den"], Q, Dv)
    if not d:
        raise NoCertifiedMethod("the segment lies inside the singular locus")
    N = [[[] for _ in range(r)] for _ in range(r)]
    for i, Mi in enumerate(core["num"]):
        if Dv[i] == _Z:
            continue
        for idx, terms in enumerate(Mi):
            a, b = divmod(idx, r)
            N[a][b] = _add(N[a][b], _scal(Dv[i], _restrict_mpoly(terms, Q, Dv)))
    dd = _der(d)
    rows = [[[_ONE] if j == 0 else [] for j in range(r)]]
    for k in range(r):
        u = rows[-1]
        new = []
        for b in range(r):
            acc = _add(_mul(_der(u[b]), d), _scal(-k, _mul(dd, u[b])))
            for a in range(r):
                if u[a] and N[a][b]:
                    acc = _add(acc, _mul(u[a], N[a][b]))
            new.append(acc)
        rows.append(new)
    rng = random.Random(12345)
    pt = QQi(Fraction(rng.randint(3, 997), 1009), Fraction(rng.randint(3, 997), 1013))
    for m in range(1, r + 1):
        V = [[_ev(_mul(_pow(d, m - k), rows[k][j]), pt) for j in range(r)] for k in range(m + 1)]
        rank, cols = _rank_cols(V[:m])
        if rank < m:
            continue                      # (cannot happen: the first m rows were independent at m - 1)
        if _rank_cols(V)[0] == m + 1:
            continue
        vrows = [[_mul(_pow(d, m - k), rows[k][j]) for j in cols] for k in range(m + 1)]
        cs = []
        for k in range(m + 1):
            minor = [vrows[i] for i in range(m + 1) if i != k]
            det = _det(minor)
            cs.append(det if k % 2 == 0 else _scal(-1, det))
        # exact check on every column
        for j in range(r):
            acc = []
            for k in range(m + 1):
                acc = _add(acc, _mul(cs[k], _mul(_pow(d, m - k), rows[k][j])))
            if acc:
                raise NoCertifiedMethod("the cyclic-vector relation failed its exact check (degenerate point)")
        g = []
        for c in cs:
            g = _gcd(g, c) if g else _gcd(c, c)
        if g and len(g) > 1:
            cs = [_divmod(c, g)[0] for c in cs]
        lc = next(c for c in reversed(cs[-1]) if c != _Z)
        cs = [_scal(_ONE / lc, c) for c in cs]
        return dict(d=d, N=N, rows=rows, order=m, coeffs=cs, delta=Dv)
    raise NoCertifiedMethod("no scalar equation found for the restriction of the system to the line")


def _rank_cols(V):
    """(rank, pivot columns) of a small matrix over Q(i) (exact)."""
    M = [list(r) for r in V]
    rank, cols = 0, []
    ncols = len(M[0]) if M else 0
    for c in range(ncols):
        piv = next((i for i in range(rank, len(M)) if M[i][c] != _Z), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        for i in range(len(M)):
            if i != rank and M[i][c] != _Z:
                f = M[i][c] / M[rank][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rank])]
        cols.append(c)
        rank += 1
    return rank, cols


def _residue_exponents(info):
    """Exponents of the restricted system at u = 1 (eigenvalues of R = N(1)/d'(1), exact) or raise."""
    d, N = info["d"], info["N"]
    if _ev(d, _ONE) != _Z:
        raise NoCertifiedMethod("internal: the point is not on the locus of the restricted system")
    dp = _ev(_der(d), _ONE)
    if dp == _Z:
        raise NoCertifiedMethod("the segment meets the singular locus tangentially or at a multiple point (a "
                                "non-simple pole of the restricted connection): the limit is not implemented")
    r = len(N)
    R = [[_ev(N[a][b], _ONE) / dp for b in range(r)] for a in range(r)]
    # characteristic polynomial det(lambda I - R) over Q(i)
    M = [[([-R[a][b], _ONE] if R[a][b] != _Z else [_Z, _ONE]) if a == b else
          ([-R[a][b]] if R[a][b] != _Z else []) for b in range(r)] for a in range(r)]
    chi = _det(M)
    tr = R[0][0]
    for i in range(1, r):
        tr = tr + R[i][i]
    roots = _roots_exact([c.expr() for c in chi], [api.number(0), tr.expr()])
    return roots, R


def component_limit(ns, Y_Q, Q, P, digits: int):
    """(value CBall, trace lines) of lim_{u -> 1} F(Q + u (P - Q)) from the certified theta-vector Y_Q at Q."""
    info = line_ode(ns, Q, P)
    m = info["order"]
    sys_ex, R = _residue_exponents(info)
    cands = []
    for e, _ in sys_ex:
        for k in range(m + 3):
            cands.append(_simp(e + k))
    rows = [[c.expr() for c in cf] or [api.number(0)] for cf in info["coeffs"]]
    ode = LinearODE(rows, name="restriction of the Horn system to a line")
    try:
        B1 = ode.local_basis(1, 1, cands)
    except NoCertifiedMethod as exc:
        raise NoCertifiedMethod(f"local exponents of the restricted equation at the point not identified: {exc}")
    els = B1.elements
    good, bad = [], []
    for i, (lam, k) in enumerate(els):
        if _is0(lam) and k == 0:
            good.append(i)
            continue
        re = _cnum(lam).real
        if re > 0:
            continue
        bad.append((i, lam, k))
    ex_txt = ", ".join(f"{api.to_text(e)}" + (f" (x{mu})" if mu > 1 else "") for e, mu in sys_ex)
    trace = [f"restriction to the segment {Q} -> {P}: scalar equation of order {m}; exponents of the restricted "
             f"system at the point: {ex_txt}"]
    # initial jet at u = 0: f^(k)(0) = u_k(0)/d(0)^k . Y(Q)
    d0 = _ev(info["d"], _Z)
    jet = []
    for k in range(m):
        w = [_ev(info["rows"][k][j], _Z) / (_pow_q(d0, k)) for j in range(len(Y_Q))]
        acc = CBall(0)
        for wj, y in zip(w, Y_Q):
            if wj != _Z:
                acc = acc + y * CBall(wj.re, wj.im)
        jet.append(acc)
    M = None
    for frac in (0.3, 0.15, 0.06):
        # the kernel's Frobenius majorant can be pessimistic: evaluation points closer to the singular point
        e = B1.eval_point(_Z, frac)
        pts = _detour(ode, [_Z, e], digits)
        try:
            M = _connect(ode, pts, None, B1, [[b.dump] for b in jet], digits + 10)
            break
        except NumericalPrecisionError as exc:
            last = exc
    if M is None:
        raise last
    coef = M.column(0)
    if bad:
        nonzero = [(lam, k) for i, lam, k in bad if not coef[i].contains_zero()]
        if nonzero:
            lam, k = nonzero[0]
            raise NoCertifiedMethod(
                f"F has no finite limit at {P}: the local solution u^({api.to_text(lam)})"
                + (f" log^{k}" if k else "") + " (Re <= 0) has a nonzero coefficient", hint="the point is a pole or "
                "branch point of this germ")
        raise NoCertifiedMethod(f"cannot decide the limit at {P}: local exponents with Re <= 0 ("
                                + ", ".join(api.to_text(l) for _, l, _ in bad) + ") whose coefficients are not "
                                "separated from 0")
    if not good:
        val = CBall(0)
    else:
        val = coef[good[0]]
        for i in good[1:]:
            val = val + coef[i]
    trace.append("Frobenius basis at the point: " + ", ".join(
        f"u^({api.to_text(l)})" + (f" log^{k}" if k else "") for l, k in els)
        + "; the limit is the coefficient of u^0 (the other exponents have positive real part)")
    return val, trace


def _pow_q(x, k):
    out = _ONE
    for _ in range(k):
        out = out * x
    return out


def _detour(ode, pts, digits):
    """Insert waypoints so that no segment passes through a singular disk of the scalar ODE other than the end
    point's (apparent singularities: any detour gives the same value)."""
    disks = []
    for dump, rad in ode.singular_disks(min(digits, 30)):
        c = complex(CBall.from_dump(dump))
        if abs(c - 1) <= rad + 1e-12:
            continue
        disks.append((c, rad))
    out = [pts[0]]
    for a, b in zip(pts, pts[1:]):
        segs = [(a, b)]
        for _ in range(12):
            bad = None
            for s0, s1 in segs:
                for c, rad in disks:
                    if _dist(c, complex(s0), complex(s1)) <= max(2 * rad, 1e-6):
                        bad = (s0, s1, c)
                        break
                if bad:
                    break
            if not bad:
                break
            s0, s1, c = bad
            mid = (complex(s0) + complex(s1)) / 2
            dirn = complex(s1) - complex(s0)
            nrm = 1j * dirn / abs(dirn)
            side = 1 if ((c - mid) / nrm).real < 0 else -1
            w = mid + side * nrm * max(0.3 * abs(dirn), 0.2)
            wq = QQi(Fraction(w.real).limit_denominator(4096), Fraction(w.imag).limit_denominator(4096))
            i = segs.index((s0, s1))
            segs[i:i + 1] = [(s0, wq), (wq, s1)]
        out.extend(s1 for _, s1 in segs)
    return out


def _dist(p, s0, s1):
    d = s1 - s0
    L2 = abs(d) ** 2
    if L2 == 0:
        return abs(p - s0)
    t = max(0.0, min(1.0, ((p - s0) * d.conjugate()).real / L2))
    return abs(p - (s0 + t * d))


# ============================================================================================== germs on the locus

def _limit_with_escalation(ns, germ_of, Q, P, digits):
    """component_limit with the precision of Y(Q) raised until the value reaches ``digits``."""
    extra = 10
    for _ in range(4):
        g = germ_of(digits + extra)
        val, tr = component_limit(ns, g.Y, Q, P, digits + extra // 2)
        acc = val.accuracy_digits()
        if acc >= digits:
            return g, val, tr
        extra += int(digits - acc) + 15 if math.isfinite(acc) else digits
    return g, val, tr + [f"W_NEAR_SINGULAR: only {acc:.1f} digits reached"]


def _make_germ(H, vals, ns, P, val, path, digits, trace, comps):
    from .multi import MultiGerm
    return MultiGerm(series=H, values=vals, point=tuple(P), Y=[val], path=list(path), winding={}, digits=digits,
                     basis=[list(ns.S.basis)[0]], trace=trace, restricted=comps[0] if comps else True)


def _segment_clear(ns, Q, P) -> bool:
    """The segment Q -> P meets the locus only at P (u = 1)."""
    for t, rad in ns.segment_roots(Q, P):
        if abs(t - 1) <= rad + 1e-12:
            continue
        if abs(t.imag) <= rad + 1e-12 and -rad <= t.real <= 1 + rad:
            return False
    return True


def principal_limit_germ(H, vals, ns, z, comps, digits):
    """The principal value at a point z of components not through the origin: the limit along the radial path
    (from Q = s1 z, s1 < 1). Raises BranchRequired when the radial path meets the locus before z (a cut)."""
    from .multi import _germ_from_path, _principal_path
    zero = tuple(_Z for _ in z)
    roots = ns.segment_roots(zero, z)
    dist = math.inf
    for t, rad in roots:
        if abs(t) <= rad + 1e-30 or abs(t - 1) <= rad + 1e-12:
            continue
        if abs(t.imag) <= rad and 0 < t.real < 1 + rad:
            raise BranchRequired(f"the radial path to {z} meets the singular locus at s = {t.real:.6g} before the "
                                 "point (a cut of the principal sheet): give an explicit path that fixes the side")
        dist = min(dist, abs(t - 1))
    eps = Fraction(min(0.5, 0.4 * dist)).limit_denominator(256) if math.isfinite(dist) else Fraction(1, 2)
    if eps <= 0:
        eps = Fraction(1, 1024)
    Q = tuple(c * (1 - eps) for c in z)
    path = _principal_path(H, vals, ns, Q)
    names = ", ".join(api.to_text(c) for c in comps)
    base = [f"the point lies on {names} = 0 (not through the origin): principal value = limit along the radial "
            f"path, from {Q}"]
    g, val, tr = _limit_with_escalation(ns, lambda dd: _germ_from_path(H, vals, ns, path, dd, base), Q, z, digits)
    if all(c.im == 0 for c in z) and all((qqi(v) is not None and qqi(v).im == 0) for v in vals.values()) \
            and abs(val.im) <= val.im_rad:
        # real parameters, a real point and a real radial path off the locus: F is real (Schwarz reflection)
        val = CBall(val.re, 0, val.re_rad, 0)
    return _make_germ(H, vals, ns, z, val, g.path + [tuple(z)], digits, g.trace + tr, comps)


def limit_along_path(H, vals, ns, path, digits, trace):
    """The germ of a path whose last point lies on the locus: transport to path[-2], then the limit along the last
    segment (which must meet the locus only at its end)."""
    from .multi import _germ_from_path
    P, Q = path[-1], path[-2]
    comps = ns.on_locus(P)
    if ns.on_locus(Q):
        raise UnsupportedDomainError("the path runs along the singular locus")
    if not _segment_clear(ns, Q, P):
        raise UnsupportedDomainError("the last segment of the path meets the singular locus before its end point")
    g, val, tr = _limit_with_escalation(ns, lambda dd: _germ_from_path(H, vals, ns, path[:-1], dd, trace), Q, P,
                                        digits)
    names = ", ".join(api.to_text(c) for c in comps)
    return _make_germ(H, vals, ns, P, val, list(path), digits,
                      g.trace + [f"the end point lies on {names} = 0: limit along the last segment"] + tr, comps)

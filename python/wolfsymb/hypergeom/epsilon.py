"""Parameter derivatives and epsilon expansions of pFq (HG4; HGE-1 §6.3, §9.4, gate H-B16).

Parameter derivatives
---------------------
``diff`` of a pFq head in a parameter gives the reserved head ``hypergeometricPFQDerivative(p, q, m.., n.., a.., b.., z)``
(the fixed heads 0F1/1F1/2F1 give their derivative heads; Mathematica: Derivative[{m..}, {n..}, 0][HypergeometricPFQ]
[{a..}, {b..}, z]); ``hyper_parameter_derivative(F, wrt, order)`` builds it. Certified values:

- inside the disk of convergence (p <= q: all z; q+1Fq: |z| < 1) the C++ evaluator sums the parameter power
  series with Arb's rigorous tail bound (polarization for mixed orders; cpp/hypergeom/derivative.cpp);
- outside (q+1Fq, |z| >= 1, principal branch) ``pfq_parameter_derivative`` continues G_k = d^k F/dx^k (x one upper
  or lower parameter) by the certified path transport of HG3: L is affine in x, L G_k = k (-dL/dx) G_(k-1) and
  (-dL/dx) G_(k-1) = c z d^(k-1) F(shifted parameters) (upper a_i: a_j + 1 for j != i; lower b_j: a + 1, b_j + 1), so
  R_k = R_(k-1)(shifted)[theta -> theta - 1] o L annihilates G_k (order (k + 1) r, R_0 = L); the initial data are the
  exact Taylor coefficients of G_k at 0 (derivatives of products of Pochhammer symbols).

Epsilon expansions
------------------
``hyper_epsilon_expand(F, eps, order)`` for a_i = a_i0 + alpha_i eps, b_j = b_j0 + beta_j eps (alpha, beta numbers or
polynomials in other symbols):

1. the series coefficients c_n(eps) = prod (a_i)_n / (prod (b_j)_n n!) are expanded exactly as truncated Laurent
   series in eps (a lower parameter at a non-positive integer gives eps-poles; an upper one a zero factor);
2. for integer base points every coefficient F_k(z) lies in the span of r(z) H(w; z) with harmonic polylogarithms
   H(w; z) in the letters 0, 1 (words not ending in 0: analytic at z = 0) and r in {z^m, (1 - z)^(-j)} (Moch, Uwer
   and Weinzierl 2002: nested sums of integer-shifted parameters are multiple polylogarithms Li_(m..)(z, 1, ..)); the
   coefficients of that ansatz are rational and are found by exact linear algebra on the Taylor coefficients
   (modular elimination, rational reconstruction, exact verification on every equation);
3. certification (numeric alpha, beta): the candidate satisfies the eps-hierarchy of the hypergeometric equation
   exactly, sum_m (P_m(theta) - z Q_m(theta)) F_(K-m) = 0 for every K (HPL derivatives close on the ansatz, so the
   check is an identity of rational functions per word), and its Taylor coefficients agree beyond every indicial
   root at 0 — so it IS the coefficient (trust "symbolically_certified"); with symbolic alpha, beta the identity is
   checked on the Taylor coefficients only ("numerically_crosschecked");
4. at z = 1 (convergent cases) the regularized limit of the HPLs gives MZVs, reduced by zeta_reduce;
5. half-integer base points (eps_algebraic.py): the same ansatz on the double cover where sqrt(1 - z), sqrt(z) or
   sqrt(z (1 - z)) is rational (z = 4u/(1 + u)^2, z = u^2, z = -u^2/(4(1 - u)); Goncharov G-functions in the letters
   {0, 1, -1} or {0, 1, 2}, optionally times sqrt(1 - z)), certified by the eps-hierarchy as an identity in u; at
   z = 1 (maps u = 1) Euler sums;
6. otherwise (elliptic families such as 2F1(1/2, 1/2; 1; z), other rational base points, a failed fit) the answer is
   holonomic: the eps-hierarchy of operators and certified numerics of each coefficient (Arb power series in eps,
   |z| < 1 for q+1Fq, any z for p <= q).

The linear algebra is modular (eps_algebraic.fit_ansatz: elimination mod word-size primes, CRT, rational
reconstruction); a candidate is verified exactly on the Taylor coefficients up beyond every indicial root at 0 and
modulo a further prime on all of them; with the exact hierarchy identity that proves it (weights 5-6 in seconds).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from fractions import Fraction
from itertools import product as _iproduct

from .. import _core, api
from ..api import Expr, number
from ..errors import NoCertifiedMethod, ParameterPole, UnsupportedDomainError
from .continuation import (CBall, ContinuationPath, LinearODE, QQi, _as_expr, _connect, _int_value, _is0, _simp,
                           hyper_spec, qqi)

__all__ = ["hyper_parameter_derivative", "pfq_parameter_derivative", "hyper_parameter_series", "EpsilonExpansion",
           "hyper_epsilon_expand"]


# ============================================================================================== derivative nodes


def _param_slot(spec, wrt):
    """('a', i) or ('b', j) for a parameter given as an index tuple or as the (unique) slot holding the Expr wrt."""
    if isinstance(wrt, tuple) and len(wrt) == 2 and wrt[0] in ("a", "b"):
        return wrt
    w = _as_expr(wrt)
    hits = [("a", i) for i, x in enumerate(spec.a) if x == w] + [("b", j) for j, x in enumerate(spec.b) if x == w]
    if len(hits) != 1:
        raise UnsupportedDomainError(f"cannot identify the parameter {wrt}: give ('a', i) or ('b', j)")
    return hits[0]


def hyper_parameter_derivative(F, wrt, order: int = 1) -> Expr:
    """d^order F / d(parameter)^order as a derivative node (hypergeometricPFQDerivative, or a derivative head of the
    fixed heads). ``wrt``: ('a', i), ('b', j) (0-based slots) or the parameter expression when it occupies one slot."""
    spec = hyper_spec(F)
    if spec.kind != "pfq" or spec.regularized:
        raise UnsupportedDomainError("hyper_parameter_derivative: an ordinary pFq head")
    side, i = _param_slot(spec, wrt)
    mu = [0] * spec.p
    nu = [0] * spec.q
    (mu if side == "a" else nu)[i] = int(order)
    z = spec.z if spec.z is not None else api.symbol("z")
    return _derivative_node(spec, mu, nu, z)


def _derivative_node(spec, mu, nu, z) -> Expr:
    ctx = _as_expr(z).context
    args = [number(spec.p), number(spec.q)] + [number(m) for m in mu] + [number(n) for n in nu] + \
        [_as_expr(x) for x in spec.a] + [_as_expr(x) for x in spec.b] + [_as_expr(z)]
    return _core.function("hypergeometricPFQDerivative", -1, ctx)(*args)


# ============================================================================================== exact Taylor jets


def _poch_jet(x0, n: int, order: int) -> list:
    """Coefficients t^0..t^order of (x0 + t)_n (exact)."""
    c = [Fraction(1)] + [Fraction(0)] * order
    for k in range(n):
        v = x0 + k
        nc = [Fraction(0)] * (order + 1)
        for d in range(order + 1):
            nc[d] += c[d] * v
            if d + 1 <= order:
                nc[d + 1] += c[d]
        c = nc
    return c


def _inv_jet(c: list, order: int) -> list:
    if c[0] == 0:
        raise ParameterPole("the derivative is taken at a lower-parameter pole")
    out = [Fraction(0)] * (order + 1)
    out[0] = 1 / c[0]
    for d in range(1, order + 1):
        out[d] = -sum(c[j] * out[d - j] for j in range(1, d + 1)) / c[0]
    return out


def _deriv_taylor(spec, side: str, idx: int, k: int, N: int) -> list:
    """Taylor coefficients g_0..g_(N-1) of d^k F/dx^k (x = a_idx or b_idx) for exact rational parameters."""
    a = [_frac(x) for x in spec.a]
    b = [_frac(x) for x in spec.b]
    out = []
    fact = Fraction(1)
    for n in range(N):
        if n:
            fact *= n
        jet = [Fraction(1)] + [Fraction(0)] * k
        const = Fraction(1, 1) / fact
        for i, x in enumerate(a):
            if side == "a" and i == idx:
                jet = _mul_jets(jet, _poch_jet(x, n, k), k)
            else:
                const *= _poch_jet(x, n, 0)[0]
        for j, x in enumerate(b):
            if side == "b" and j == idx:
                jet = _mul_jets(jet, _inv_jet(_poch_jet(x, n, k), k), k)
            else:
                pv = _poch_jet(x, n, 0)[0]
                if pv == 0:
                    raise ParameterPole(f"pFq has a pole at the lower parameter {x}")
                const /= pv
        out.append(const * jet[k] * math.factorial(k))
    return out


def _mul_jets(p, q, order):
    r = [Fraction(0)] * (order + 1)
    for i, x in enumerate(p):
        if x == 0:
            continue
        for j in range(order + 1 - i):
            r[i + j] += x * q[j]
    return r


def _frac(x) -> Fraction:
    q = qqi(_as_expr(x))
    if q is None or q.im != 0:
        raise UnsupportedDomainError("exact real rational parameters are needed here")
    return q.re


# ============================================================================================== theta operators


class _ThetaOp:
    """sum_m z^m P_m(theta), P_m as coefficient lists (Fractions) in theta."""

    def __init__(self, terms: dict):
        self.terms = {m: _ptrim_f(p) for m, p in terms.items() if any(c != 0 for c in p)}

    @classmethod
    def hypergeometric(cls, a, b) -> "_ThetaOp":
        P = [Fraction(0), Fraction(1)]
        for x in b:
            P = _pmul_f(P, [x - 1, Fraction(1)])
        Q = [Fraction(1)]
        for x in a:
            Q = _pmul_f(Q, [x, Fraction(1)])
        return cls({0: P, 1: [-c for c in Q]})

    def shift_theta(self, s) -> "_ThetaOp":
        """P_m(theta) -> P_m(theta + s)."""
        return _ThetaOp({m: _pshift_f(p, s) for m, p in self.terms.items()})

    def compose(self, other: "_ThetaOp") -> "_ThetaOp":
        """self o other: (z^m P(theta)) (z^n Q(theta)) = z^(m+n) P(theta + n) Q(theta)."""
        out = {}
        for m, P in self.terms.items():
            for n, Q in other.terms.items():
                R = _pmul_f(_pshift_f(P, n), Q)
                out[m + n] = _padd_f(out.get(m + n, []), R)
        return _ThetaOp(out)

    def order(self) -> int:
        return max(len(p) - 1 for p in self.terms.values())

    def to_ode(self, name="") -> LinearODE:
        r = self.order()
        M = max(self.terms)
        alphas = []
        for k in range(r + 1):
            alphas.append([number(self.terms[m][k]) if (m in self.terms and k < len(self.terms[m])) else number(0)
                           for m in range(M + 1)])
        return LinearODE.from_theta(alphas, singular=[number(0), number(1)], name=name)

    def indicial_roots_candidates(self) -> list:
        return self.terms.get(0, [])


def _ptrim_f(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def _pmul_f(p, q):
    if not p or not q:
        return []
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def _padd_f(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def _pshift_f(p, s):
    """p(theta + s)."""
    out = [Fraction(0)] * len(p)
    for k, c in enumerate(p):
        for j in range(k + 1):
            out[j] += c * math.comb(k, j) * Fraction(s) ** (k - j)
    return out


def _derivative_operator(a, b, side, idx, k) -> tuple:
    """(operator R_k annihilating d^k F/dx^k, list of exponent candidates at 0)."""
    L = _ThetaOp.hypergeometric(a, b)
    cands = [Fraction(0)] + [1 - x for x in b]
    if k == 0:
        return L, cands
    if side == "a":
        a2 = [x + 1 if i != idx else x for i, x in enumerate(a)]
        b2 = list(b)
    else:
        a2 = [x + 1 for x in a]
        b2 = [x + 1 if j == idx else x for j, x in enumerate(b)]
    R, c2 = _derivative_operator(a2, b2, side, idx, k - 1)
    return R.shift_theta(-1).compose(L), cands + [c + 1 for c in c2]


def pfq_parameter_derivative(a, b, z, wrt, order: int = 1, digits: int = 30) -> CBall:
    """Certified d^order/dx^order pFq(a; b; z) for one parameter x = ``wrt`` (('a', i), ('b', j) or the value), exact
    rational parameters and Gaussian-rational z, on the principal branch (q+1Fq: continuous from below on z > 1).
    Inside the disk of convergence: Arb's parameter power series (the C++ evaluator); outside: path transport of
    the annihilator R_k (see the module docstring)."""
    spec = hyper_spec((list(a), list(b)))
    side, idx = _param_slot(spec, wrt)
    zq = qqi(_as_expr(z))
    if zq is None:
        raise UnsupportedDomainError("pfq_parameter_derivative needs an exact Gaussian-rational z")
    if spec.p > spec.q + 1:
        raise NoCertifiedMethod("a divergent pFq (p > q + 1) has no value without a summation prescription")
    mu, nu = [0] * spec.p, [0] * spec.q
    (mu if side == "a" else nu)[idx] = order
    inside = spec.p <= spec.q or zq.abs2() < Fraction(1, 1) * Fraction(81, 100)
    if inside:
        node = _derivative_node(spec, mu, nu, zq.expr())
        from .mb import _cb
        return _cb(api.evaluate(node, backend="arb", digits=digits))
    av = [_frac(x) for x in spec.a]
    bv = [_frac(x) for x in spec.b]
    R, cands = _derivative_operator(av, bv, side, idx, order)
    ode = R.to_ode(name=f"d^{order}/d{side}{idx} {spec.name()}")
    from .germ import _principal_path
    B0 = ode.local_basis(0, 1, [number(c) for c in sorted(set(cands))])
    els = B0.elements
    N = 2 + max([int(e) for e in (_int_value(l) for l, _ in els) if e is not None] + [0])
    g = _deriv_taylor(spec, side, idx, order, N + 1)
    col = []
    for lam, kk in els:
        n = _int_value(lam)
        col.append([number(g[n]) if (kk == 0 and n is not None and 0 <= n < len(g)) else number(0)])
    path = _principal_path(spec, zq)
    pts = list(path.points)
    e = B0.eval_point(pts[1])
    run = [e] + (pts[1:] if pts[1] != e else pts[2:])
    M = _connect(ode, run, B0, None, col, digits + 5)
    return M[0, 0]


def hyper_parameter_series(F, epsilon, order: int, z=None, digits: int = 30) -> tuple:
    """(valuation, [CBall]) : certified Laurent coefficients eps^v .. eps^order of F(a0 + alpha eps; b0 + beta eps; z)
    at a numeric z (Arb power series in eps for p <= q and for q+1Fq with |z| < 1; q+1Fq at |z| >= 1 (z != 1, no
    eps-pole, not terminating, rational parameters): the directional derivative system of pderiv along the principal
    path). Parameters linear in eps with numeric coefficients."""
    spec = hyper_spec(F)
    data = _linear_parameters(spec, epsilon)
    zz = _as_expr(spec.z if z is None else z)
    if _core.free_symbols(zz):
        raise UnsupportedDomainError("hyper_parameter_series needs a numeric z")
    for (_, al) in data["a"] + data["b"]:
        if not isinstance(al, Fraction):
            raise UnsupportedDomainError("numeric eps-directions are needed for numerics")
    poles = []
    for (b0, be) in data["b"]:
        m = None
        if b0.denominator == 1 and b0 <= 0:
            if be == 0:
                raise ParameterPole(f"pFq has a pole at the lower parameter {b0}")
            m = int(-b0)
        poles.append(-1 if m is None else m)
    nterms = -1
    for (a0, al) in data["a"]:
        if al == 0 and a0.denominator == 1 and a0 <= 0:
            nterms = int(-a0) + 1 if nterms < 0 else min(nterms, int(-a0) + 1)
    P = sum(1 for m in poles if m >= 0)
    length = order + P + 1
    zq = qqi(zz)
    if (spec.p == spec.q + 1 and P == 0 and nterms < 0 and zq is not None and zq.abs2() >= 1
            and zq != QQi(1)):
        # beyond Arb's disk: the directional derivative system (pderiv; certified transport of the derivative
        # family along the principal path)
        from .pderiv import pfq_directional_series
        coeffs = pfq_directional_series([x for x, _ in data["a"]], [x for x, _ in data["b"]], zq,
                                        [y for _, y in data["a"]] + [y for _, y in data["b"]], order, digits)
        return 0, coeffs
    fr = lambda x: api.rational(x.numerator, x.denominator)   # noqa: E731
    val, dumps = _core.hyp_parameter_series([fr(x) for x, _ in data["a"]], [fr(y) for _, y in data["a"]],
                                            [fr(x) for x, _ in data["b"]], [fr(y) for _, y in data["b"]], zz,
                                            number(0), poles, nterms, length, digits, False)
    return val, [CBall.from_dump(d) for d in dumps]


# ============================================================================================== polynomials in symbols


class _P:
    """A Laurent polynomial in the direction symbols with Fraction coefficients: {exponent tuple: Fraction}."""

    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def const(c, n):
        return _P({(0,) * n: Fraction(c)}) if c else _P()

    def __add__(self, o):
        r = dict(self.d)
        for k, v in o.d.items():
            r[k] = r.get(k, 0) + v
        return _P(r)

    def __neg__(self):
        return _P({k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        if isinstance(o, (int, Fraction)):
            return _P({k: v * o for k, v in self.d.items()})
        r = {}
        for k1, v1 in self.d.items():
            for k2, v2 in o.d.items():
                k = tuple(x + y for x, y in zip(k1, k2))
                r[k] = r.get(k, 0) + v1 * v2
        return _P(r)

    def is_zero(self):
        return not self.d

    def monomial_inverse(self):
        if len(self.d) != 1:
            raise UnsupportedDomainError("a lower parameter at a pole needs a monomial eps-direction")
        (k, v), = self.d.items()
        return _P({tuple(-x for x in k): 1 / v})


class _Lau:
    """Truncated Laurent series in eps: coefficients c[i] of eps^(val + i), i <= top - val (absolute order top)."""

    def __init__(self, val, coeffs, top, n):
        self.val, self.c, self.top, self.n = val, list(coeffs), top, n
        self._trim()

    def _trim(self):
        keep = self.top - self.val + 1
        self.c = self.c[:max(keep, 0)]

    def mul_linear(self, c0: Fraction, c1: _P):
        """times (c0 + c1 eps)."""
        if c0 == 0:
            if c1.is_zero():
                return _Lau(self.top + 1, [], self.top, self.n)
            return _Lau(self.val + 1, [x * c1 for x in self.c], self.top, self.n)
        out = [x * c0 for x in self.c] + [_P()]
        for i, x in enumerate(self.c):
            out[i + 1] = out[i + 1] + x * c1
        return _Lau(self.val, out, self.top, self.n)

    def div_linear(self, c0: Fraction, c1: _P):
        """divided by (c0 + c1 eps)."""
        if c0 == 0:
            if c1.is_zero():
                raise ParameterPole("a lower parameter at a pole without an eps-direction")
            inv = c1.monomial_inverse()
            return _Lau(self.val - 1, [x * inv for x in self.c], self.top, self.n)
        # the stored coefficients are exact (implicit zeros beyond): the quotient is known to absolute order top
        L = max(self.top - self.val + 1, 0)
        inv = [_P.const(Fraction(1) / c0, self.n)]
        r = c1 * (-Fraction(1) / c0)
        for _ in range(1, L):
            inv.append(inv[-1] * r)
        out = [_P() for _ in range(L)]
        for i, x in enumerate(self.c[:L]):
            for j in range(L - i):
                out[i + j] = out[i + j] + x * inv[j]
        return _Lau(self.val, out, self.top, self.n)

    def scale(self, s: Fraction):
        return _Lau(self.val, [x * s for x in self.c], self.top, self.n)

    def coeff(self, k) -> _P:
        i = k - self.val
        return self.c[i] if 0 <= i < len(self.c) else _P()


def _to_poly(e, syms) -> _P:
    """An Expr polynomial in syms (rational coefficients) as _P."""
    import sympy
    n = len(syms)
    if not _core.free_symbols(_as_expr(e)):
        q = qqi(_as_expr(e))
        if q is None or q.im != 0:
            raise UnsupportedDomainError("eps-directions must be real rational or polynomials in symbols")
        return _P.const(q.re, n)
    names = [str(s) for s in syms]
    sy = sympy.symbols(names)
    expr = sympy.sympify(api.to_text(_as_expr(e)).replace("^", "**"), locals=dict(zip(names, sy)))
    poly = sympy.Poly(sympy.expand(expr), *sy)
    out = {}
    for mon, c in poly.terms():
        out[tuple(int(x) for x in mon)] = Fraction(int(c.p), int(c.q))
    return _P(out)


def _linear_parameters(spec, eps) -> dict:
    """{'a': [(a0, alpha)], 'b': [...], 'syms': [...]}: base points (Fractions) and directions (Fraction, or _P over
    the other symbols)."""
    eps = _as_expr(eps)
    syms = set()
    raw = {"a": [], "b": []}
    for side, xs in (("a", spec.a), ("b", spec.b)):
        for x in xs:
            x = _as_expr(x)
            x0 = _simp(api.substitute(x, {eps: 0}))
            al = _simp(api.diff(x, eps))
            if not _is0(_simp(api.diff(al, eps))):
                raise UnsupportedDomainError(f"the parameter {x} is not linear in {eps}")
            if _core.free_symbols(x0):
                raise UnsupportedDomainError(f"the base point {x0} of {x} must be a number")
            syms |= set(_core.free_symbols(al))
            raw[side].append((x0, al))
    syms = sorted(syms, key=str)
    out = {"syms": syms}
    for side in ("a", "b"):
        lst = []
        for x0, al in raw[side]:
            q = qqi(x0)
            if q is None or q.im != 0:
                raise UnsupportedDomainError("base points must be real rational numbers")
            if _core.free_symbols(al):
                lst.append((q.re, _to_poly(al, syms)))
            else:
                qa = qqi(al)
                if qa is None or qa.im != 0:
                    raise UnsupportedDomainError("eps-directions must be real rational or polynomials in symbols")
                lst.append((q.re, qa.re))
        out[side] = lst
    return out


def _coefficient_series(data, N: int, top: int) -> list:
    """c_n(eps) for n < N as _Lau (absolute order top)."""
    n_s = len(data["syms"])

    def P(x):
        return x if isinstance(x, _P) else _P.const(x, n_s)
    out = []
    cur = _Lau(0, [_P.const(1, n_s)], top, n_s)
    for n in range(N):
        out.append(cur)
        nxt = cur
        for (a0, al) in data["a"]:
            nxt = nxt.mul_linear(a0 + n, P(al))
        for (b0, be) in data["b"]:
            nxt = nxt.div_linear(b0 + n, P(be))
        cur = nxt.scale(Fraction(1, n + 1))
    return out


# ============================================================================================== HPL ansatz


def _words(W: int) -> list:
    out = [()]
    for L in range(1, W + 1):
        for w in _iproduct((0, 1), repeat=L - 1):
            out.append(tuple(w) + (1,))
    return out


def _hpl_taylor(words, N: int) -> dict:
    """Taylor coefficients h[0..N-1] of H(w; z) (letters 0, 1, Remiddi-Vermaseren: H(1; z) = -log(1 - z))."""
    memo = {(): [Fraction(1)] + [Fraction(0)] * (N - 1)}

    def get(w):
        if w in memo:
            return memo[w]
        inner = get(w[1:])
        h = [Fraction(0)] * N
        if w[0] == 0:
            for n in range(1, N):
                h[n] = inner[n] / n
        else:
            acc = Fraction(0)
            for n in range(1, N):
                acc += inner[n - 1]
                h[n] = acc / n
        memo[w] = h
        return h
    return {w: get(w) for w in words}


def _prefactors(I: int, P: int, J: int) -> list:
    """('z', m) for z^m, -I <= m <= P, and ('u', j) for (1 - z)^(-j), 1 <= j <= J."""
    return [("z", m) for m in range(-I, P + 1)] + [("u", j) for j in range(1, J + 1)]


def _basis_laurent(pref, h, lo: int, N: int) -> list:
    """Laurent coefficients n = lo .. N-1 of pref * H."""
    kind, m = pref
    if kind == "z":
        return [h[n - m] if 0 <= n - m < len(h) else Fraction(0) for n in range(lo, N)]
    g = list(h[:N]) + [Fraction(0)] * max(0, N - len(h))
    for _ in range(m):                      # (1 - z)^(-1): partial sums
        acc = Fraction(0)
        for i in range(N):
            acc += g[i]
            g[i] = acc
    return [Fraction(0)] * (-lo if lo < 0 else 0) + g[max(lo, 0):N]


_PRIMES = [2147483629, 2147483587, 2147483579, 2147483563, 2147483549, 2147483543, 2147483497, 2147483489,
           2147483477, 2147483423, 2147483399, 2147483353, 2147483323, 2147483269, 2147483249, 2147483237]


def _solve_mod(A, rhs, p):
    """A particular solution of A x = rhs over F_p (numpy int64 elimination); None if inconsistent."""
    import numpy as np
    m, n = len(A), len(A[0])
    M = np.zeros((m, n + 1), dtype=np.int64)
    for i in range(m):
        for j in range(n):
            M[i, j] = A[i][j] % p
        M[i, n] = rhs[i] % p
    row, piv = 0, []
    for col in range(n):
        if row >= m:
            break
        nz = np.nonzero(M[row:, col])[0]
        if nz.size == 0:
            continue
        r = row + int(nz[0])
        if r != row:
            M[[row, r]] = M[[r, row]]
        inv = pow(int(M[row, col]), p - 2, p)
        M[row] = (M[row] * inv) % p
        others = np.nonzero(M[:, col])[0]
        for r2 in others:
            if r2 == row:
                continue
            f = int(M[r2, col])
            M[r2] = (M[r2] - f * M[row]) % p
        piv.append(col)
        row += 1
    # consistency
    for i in range(row, m):
        if M[i, n] % p != 0:
            return None
    x = [0] * n
    for i, col in enumerate(piv):
        x[col] = int(M[i, n])
    return x, piv


def _ratrec(a, m):
    """Rational reconstruction of a mod m (|num|, den <= sqrt(m/2)); None if none."""
    bound = math.isqrt(m // 2)
    r0, r1 = m, a % m
    s0, s1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    if math.gcd(r1, abs(s1)) != 1:
        return None
    return Fraction(r1, s1)


def _solve_rational(rows, rhs):
    """Exact rational solution of the (overdetermined, consistent) system rows x = rhs (Fractions), by modular
    elimination + CRT + rational reconstruction, verified exactly (integer arithmetic); None if no solution / not
    found."""
    m = len(rows)
    if m == 0:
        return None
    # integer rows (scaled by the lcm of the row's denominators)
    A, B = [], []
    for r, b in zip(rows, rhs):
        den = b.denominator
        for x in r:
            d = x.denominator
            if d != 1:
                den = den * d // math.gcd(den, d)
        A.append([x.numerator * (den // x.denominator) if x else 0 for x in r])
        B.append(b.numerator * (den // b.denominator))
    nz = [[(j, v) for j, v in enumerate(row) if v] for row in A]

    def verify(cand):
        D = 1
        for c in cand:
            d = c.denominator
            if d != 1:
                D = D * d // math.gcd(D, d)
        num = [c.numerator * (D // c.denominator) for c in cand]
        return all(sum(v * num[j] for j, v in row) == b * D for row, b in zip(nz, B))

    sols, mod, piv0 = None, 1, None
    for p in _PRIMES:
        res = _solve_mod(A, B, p)
        if res is None:
            return None
        x, piv = res
        if piv0 is None:
            piv0 = piv
        elif piv != piv0:
            continue
        if sols is None:
            sols, mod = x, p
        else:
            # CRT
            inv = pow(mod % p, p - 2, p)
            sols = [s + mod * (((xi - s) * inv) % p) for s, xi in zip(sols, x)]
            mod *= p
        cand = [_ratrec(s, mod) for s in sols]
        if any(c is None for c in cand):
            continue
        if verify(cand):
            return cand
    return None


def _hpl_taylor_mod(words, N: int, p: int) -> dict:
    """_hpl_taylor modulo the prime p."""
    inv = [0, 1] + [0] * max(0, N - 2)
    for n in range(2, N):
        inv[n] = (p - (p // n) * inv[p % n] % p) % p
    memo = {(): [1] + [0] * (N - 1)}

    def get(w):
        if w in memo:
            return memo[w]
        inner = get(w[1:])
        h = [0] * N
        if w[0] == 0:
            for n in range(1, N):
                h[n] = inner[n] * inv[n] % p
        else:
            acc = 0
            for n in range(1, N):
                acc += inner[n - 1]
                h[n] = acc % p * inv[n] % p
        memo[w] = h
        return h
    return {w: get(w) for w in words}


def _basis_laurent_mod(pref, h, lo: int, N: int, p: int) -> list:
    kind, m = pref
    if kind == "z":
        return [h[n - m] if 0 <= n - m < len(h) else 0 for n in range(lo, N)]
    g = list(h[:N]) + [0] * max(0, N - len(h))
    for _ in range(m):
        acc = 0
        for i in range(N):
            acc = (acc + g[i]) % p
            g[i] = acc
    return [0] * (-lo if lo < 0 else 0) + g[max(lo, 0):N]


def _fit(target: list, lo: int, N: int, words, prefs, htab, cache=None, ncheck: int | None = None):
    """Coefficients (rational) of the ansatz sum c_(r,w) r(z) H(w; z) matching the Laurent coefficients target[n - lo]
    (n = lo .. N-1); None if no fit. Modular elimination + CRT + rational reconstruction (eps_algebraic.fit_ansatz);
    the candidate is verified exactly on the first ``ncheck`` rows (htab needs only those) and modulo a further
    prime on all rows. The certification of hyper_epsilon_expand (the exact eps-hierarchy identity) together with
    the exact agreement beyond every indicial root proves the result."""
    from .eps_algebraic import _Arith, fit_ansatz
    cache = {} if cache is None else cache
    keys = [(pr, w) for pr in prefs for w in words]
    nrows = N - lo
    nchk = min(nrows, ncheck if ncheck is not None else nrows)
    hlen = min(len(next(iter(htab.values()))) if htab else 0, N + 2 - lo)
    exact_cols = []
    for pr, w in keys:
        key = (pr, w, lo, nchk, "x")
        if key not in cache:
            cache[key] = _basis_laurent(pr, htab[w][:max(hlen, 1)], lo, lo + nchk)
        exact_cols.append(cache[key])

    def columns_fn(q):
        hk = ("hmod", q, N, tuple(words))
        tab = cache.get(hk)
        if tab is None:
            tab = cache[hk] = _hpl_taylor_mod(words, N - lo + 2, q)
        cols = [_basis_laurent_mod(pr, tab[w], lo, N, q) for pr, w in keys]
        return [[cols[j][i] for j in range(len(keys))] for i in range(nrows)]

    def targets_fn(q):
        ar = _Arith(q)
        return [[ar.k(t) for t in target[:nrows]]]

    sol = fit_ansatz(targets_fn, columns_fn, len(keys), nchk, [target[:nchk]], exact_cols)
    if sol is None:
        return None
    return {keys[j]: c for j, c in enumerate(sol[0]) if c != 0}


# ============================================================================================== exact ODE check


class _RF:
    """P(z) / (z^i (1 - z)^j), P a Fraction coefficient list."""

    __slots__ = ("P", "i", "j")

    def __init__(self, P, i=0, j=0):
        self.P, self.i, self.j = _ptrim_f(P), i, j

    def _lift(self, i, j):
        P = self.P
        P = [Fraction(0)] * (i - self.i) + P
        for _ in range(j - self.j):
            P = _pmul_f(P, [Fraction(1), Fraction(-1)])
        return P

    def __add__(self, o):
        i, j = max(self.i, o.i), max(self.j, o.j)
        return _RF(_padd_f(self._lift(i, j), o._lift(i, j)), i, j)

    def __mul__(self, o):
        if isinstance(o, (int, Fraction)):
            return _RF([c * o for c in self.P], self.i, self.j)
        return _RF(_pmul_f(self.P, o.P), self.i + o.i, self.j + o.j)

    def theta(self):
        # z d/dz [P z^-i (1-z)^-j] = [(z P' - i P)(1 - z) + j z P] / (z^i (1-z)^(j+1))
        dP = [c * k for k, c in enumerate(self.P)]       # z P'
        A = _padd_f(dP, [-self.i * c for c in self.P])
        A = _pmul_f(A, [Fraction(1), Fraction(-1)])
        A = _padd_f(A, [Fraction(0)] + [self.j * c for c in self.P])
        return _RF(A, self.i, self.j + 1)

    def is_zero(self):
        return not self.P


def _fn_theta(f: dict) -> dict:
    """theta of sum_w r_w H(w): theta(r) H(w) + r z H'(w); z H(0, w') ' = H(w'), z H(1, w')' = z/(1 - z) H(w')."""
    out = {}
    zfac = _RF([Fraction(0), Fraction(1)], 0, 1)
    for w, r in f.items():
        t = r.theta()
        out[w] = out[w] + t if w in out else t
        if w:
            nw = w[1:]
            add = r if w[0] == 0 else r * zfac
            out[nw] = out[nw] + add if nw in out else add
    return {w: r for w, r in out.items() if not r.is_zero()}


def _fn_add(f, g, s=Fraction(1)):
    out = dict(f)
    for w, r in g.items():
        rr = r * s
        out[w] = out[w] + rr if w in out else rr
    return {w: r for w, r in out.items() if not r.is_zero()}


def _fn_mulz(f):
    zf = _RF([Fraction(0), Fraction(1)])
    return {w: r * zf for w, r in f.items()}


def _apply_poly_theta(poly: list, f: dict) -> dict:
    """sum_k poly[k] theta^k f."""
    out, cur = {}, dict(f)
    for k, c in enumerate(poly):
        if k:
            cur = _fn_theta(cur)
        if c != 0:
            out = _fn_add(out, cur, Fraction(c))
    return out


def _fit_to_fn(fit: dict) -> dict:
    f = {}
    for (pr, w), c in fit.items():
        kind, m = pr
        if kind == "z":
            r = _RF([c], 0, 0) if m == 0 else (_RF([Fraction(0)] * m + [c]) if m > 0 else _RF([c], -m, 0))
        else:
            r = _RF([c], 0, m)
        f = _fn_add(f, {w: r})
    return f


def _eps_operator_coeffs(data, top: int):
    """P_m, Q_m (theta polynomials) with L(eps) = sum eps^m (P_m(theta) - z Q_m(theta)) (numeric directions)."""
    def expand(factors):
        # factors: list of (c0 + theta) + c1 eps -> polynomial in eps with theta-polynomial coefficients
        cur = {0: [Fraction(1)]}
        for c0, c1 in factors:
            nxt = {}
            for m, p in cur.items():
                nxt[m] = _padd_f(nxt.get(m, []), _pmul_f(p, [c0, Fraction(1)]))
                if c1:
                    nxt[m + 1] = _padd_f(nxt.get(m + 1, []), [x * c1 for x in p])
            cur = nxt
        return cur
    P = expand([(Fraction(0), Fraction(0))] + [(b0 - 1, be) for b0, be in data["b"]])
    Q = expand([(a0, al) for a0, al in data["a"]])
    return P, Q


def _ode_certify(data, fns: dict, val: int, top: int) -> bool:
    """sum_m (P_m - z Q_m) F_(K-m) == 0 exactly for K = val .. top (numeric directions)."""
    P, Q = _eps_operator_coeffs(data, top)
    for K in range(val, top + 1):
        tot = {}
        for m in range(0, K - val + 1):
            f = fns.get(K - m)
            if not f:
                continue
            if m in P:
                tot = _fn_add(tot, _apply_poly_theta(P[m], f))
            if m in Q:
                tot = _fn_add(tot, _fn_mulz(_apply_poly_theta(Q[m], f)), Fraction(-1))
        if tot:
            return False
    return True


def _certify_symbolic(data, fits: dict, val: int, order: int, max_points: int = 400) -> bool:
    """The eps-hierarchy identity for symbolic directions: polynomial in the direction symbols of degree <= D per
    symbol, so it holds identically when it holds on the grid {1, ..., D + 1}^n (D = order - val + the largest
    exponent in the fitted coefficients)."""
    syms = data["syms"]
    n = len(syms)
    if any(x < 0 for f in fits.values() for mon in f for x in mon):
        return False     # Laurent monomials: not a polynomial identity
    # degree per symbol of the order-K identity: max over m of m (from L_m, linear factors) + deg F_(K-m)
    deg = {k: max([max(mon) if mon else 0 for mon in f] + [0]) for k, f in fits.items()}
    D = 0
    for K in range(val, order + 1):
        for m in range(0, K - val + 1):
            if (K - m) in deg:
                D = max(D, m + deg[K - m])
    if (D + 1) ** n > max_points:
        return False
    for point in _iproduct(range(1, D + 2), repeat=n):
        def ev(pol):
            if isinstance(pol, Fraction):
                return pol
            tot = Fraction(0)
            for mon, c in pol.d.items():
                t = c
                for x, k in zip(point, mon):
                    t *= Fraction(x) ** k
                tot += t
            return tot
        num = {"syms": [], "a": [(a0, ev(al)) for a0, al in data["a"]], "b": [(b0, ev(be)) for b0, be in data["b"]]}
        fns = {}
        for k, f in fits.items():
            g = {}
            for mon, fit in f.items():
                w = Fraction(1)
                for x, e in zip(point, mon):
                    w *= Fraction(x) ** e
                g = _fn_add(g, _fit_to_fn(fit), w)
            fns[k] = g
        if not _ode_certify(num, fns, val, order):
            return False
    return True


# ============================================================================================== expansion object


@dataclass
class EpsilonExpansion:
    """F = sum_(k >= valuation) eps^k F_k + O(eps^(order+1)).

    ``coefficients[k]``: an Expr in z (HPLs with rational prefactors; MZVs at z = 1) or None (holonomic);
    ``method[k]``: how it was obtained; ``trust``: "symbolically_certified" (exact eps-hierarchy identity and
    initial data), "numerically_crosschecked" (Taylor-coefficient fit only), or "holonomic"; ``hierarchy``: the
    operators (P_m, Q_m) of L(eps) = sum eps^m (P_m(theta) - z Q_m(theta)); ``series()``; ``evaluate(z)``."""

    function: object
    epsilon: Expr
    variable: Expr
    order: int
    valuation: int
    coefficients: dict
    method: dict
    trust: str
    hierarchy: object = None
    data: object = None
    notes: list = field(default_factory=list)
    change: object = None             # (u, u(z)) for half-integer base points (eps_algebraic), else None
    u_coefficients: dict = None       # the coefficients in the variable u of ``change``
    algebraic_map: str = None         # "y", "t" or "w" (eps_algebraic.MAPS)

    def series(self) -> Expr:
        terms = [self.epsilon ** k * c for k, c in sorted(self.coefficients.items()) if c is not None]
        return api.add(*terms) if terms else number(0)

    def evaluate(self, z, digits: int = 30) -> dict:
        """{k: CBall}: certified values of the coefficients at a numeric z (Arb power series in eps; q+1Fq needs
        |z| < 1, p <= q any z), independent of the closed forms."""
        spec = hyper_spec(self.function)
        F = spec.head(_as_expr(z)) if not isinstance(self.function, tuple) else spec.head(_as_expr(z))
        v, balls = hyper_parameter_series(F, self.epsilon, self.order, z=z, digits=digits)
        return {v + i: b for i, b in enumerate(balls) if v + i <= self.order}

    def check(self, z, digits: int = 30) -> bool:
        """The closed-form coefficients agree with the certified numerics at z to ``digits``."""
        vals = self.evaluate(z, digits)
        for k, c in self.coefficients.items():
            if c is None:
                continue
            e = api.substitute(c, {self.variable: _as_expr(z)}) if not isinstance(self.variable, str) else c
            ref = vals.get(k)
            if ref is None:
                continue
            bl = api.evaluate(e, backend="arb", digits=digits + 5)
            from .mb import _cb
            cb = _cb(bl)
            tol = max(abs(complex(ref)), 1e-300) * 10.0 ** (-digits)
            if abs(complex(cb) - complex(ref)) > tol + ref.radius + cb.radius and not cb.overlaps(ref):
                return False
        return True

    def explain(self) -> str:
        lines = [f"{self.function} = sum_k {self.epsilon}^k F_k, k = {self.valuation} .. {self.order} ({self.trust})"]
        for k in sorted(self.coefficients):
            lines.append(f"F_{k} = {self.coefficients[k]}   [{self.method.get(k, '')}]")
        lines.extend(self.notes)
        return "\n".join(lines)

    def __repr__(self):
        return f"EpsilonExpansion({self.series()} + O({self.epsilon}^{self.order + 1}), {self.trust})"


def _expr_of_fit(fit: dict, z, syms_mon=None) -> Expr:
    terms = []
    for (pr, w), c in fit.items():
        kind, m = pr
        r = z ** m if kind == "z" else (1 - z) ** (-m)
        h = api.hpl(z, *w) if w else number(1)
        terms.append(api.rational(c.numerator, c.denominator) * r * h)
    return api.add(*terms) if terms else number(0)


def _mon_expr(mon, syms) -> Expr:
    e = number(1)
    for s, k in zip(syms, mon):
        if k:
            e = e * s ** k
    return e


def hyper_epsilon_expand(F, epsilon, order: int = 2, variable=None, max_weight: int | None = None,
                         digits: int = 30, certify: bool = True) -> EpsilonExpansion:
    """The Laurent expansion in ``epsilon`` of a pFq head whose parameters are a_i0 + alpha_i eps, b_j0 + beta_j eps
    (integer or half-integer base points; alpha, beta numbers or polynomials in other symbols), through eps^order.

    Integer base points: every coefficient as HPLs H(w; z) (letters 0, 1) with rational prefactors, found exactly
    and (numeric directions) certified by the eps-hierarchy of the hypergeometric equation; at a numeric z = 1 the
    regularized HPL values (MZVs, zeta_reduce). Half-integer base points: polylogarithms of u(z) on the square-root
    cover (``change`` = (u, u(z)), ``u_coefficients``, ``algebraic_map``; module eps_algebraic), valid on the cut
    plane off the cut. Otherwise a holonomic answer (the hierarchy) with certified numerics (``evaluate``). See the
    module docstring for the method and the trust labels.

    >>> e, z = symbols("e z")
    >>> hyper_epsilon_expand(hypergeometric2F1(1, e, 1 + e, z), e, 3)    # 1 - e H(0,1) ... = 1 + sum (-1)^(k+1) e^k Li_k(z)
    """
    spec = hyper_spec(F)
    if spec.kind != "pfq" or spec.regularized:
        raise UnsupportedDomainError("hyper_epsilon_expand: an ordinary pFq head")
    if spec.p > spec.q + 1:
        raise NoCertifiedMethod("a divergent pFq (p > q + 1) has no eps-expansion as a function (no canonical value)")
    eps = _as_expr(epsilon)
    data = _linear_parameters(spec, eps)
    zarg = spec.z
    if variable is not None:
        z = _as_expr(variable)
    elif isinstance(zarg, Expr) and zarg.kind == "symbol":
        z = zarg
    else:
        z = api.symbol("z")
    numeric_z = None if (isinstance(zarg, Expr) and zarg.kind == "symbol") else zarg
    syms = data["syms"]
    numeric_dirs = not syms
    integer_base = all(x0.denominator == 1 for x0, _ in data["a"] + data["b"])
    # valuation: lower poles count -1 each, upper zeros reached by every term beyond n = 0 count +1 only for n >= 1
    poles = sum(1 for b0, be in data["b"] if b0.denominator == 1 and b0 <= 0)
    val = -poles
    top = order
    P_ops, Q_ops = (_eps_operator_coeffs(data, top) if numeric_dirs else (None, None))
    notes = []
    coeffs, method = {}, {}
    trust = "holonomic"
    if integer_base:
        # rational structure of the base coefficients: pole multiplicity in n and growth degree
        ints = [int(x0) for x0, _ in data["a"] + data["b"]]
        I = max([abs(x) for x in ints] + [1]) + 1
        deg = sum(int(x0) for x0, _ in data["a"]) - sum(int(x0) for x0, _ in data["b"]) - 1
        J = max(1, deg + 2)
        mult = len(data["b"]) + 1
        wbase = mult
        Nmax = 0
        fits = {}
        colcache = {}
        for k in range(val, order + 1):
            W0 = k - val + 1
            Wmax = max_weight if max_weight is not None else k - val + wbase + 1
            found = None
            for W in range(max(1, min(W0, Wmax)), Wmax + 1):
                words = _words(W)
                prefs = _prefactors(I, 1, J)
                U = len(words) * len(prefs)
                N = U + 25
                nchk = I + 40 + max([int(1 - b0) for b0, _ in data["b"]] + [0])
                if N > Nmax:
                    cs = _coefficient_series(data, N, top)
                    htab = _hpl_taylor(words, min(N, nchk) + I + 2)   # exact rows for the check only
                    Nmax = N
                    colcache = {}
                monos = set()
                for c in cs:
                    monos |= set(c.coeff(k).d.keys())
                if not monos:
                    found = {}
                    break
                res = {}
                ok = True
                for mon in sorted(monos):
                    target = [Fraction(0)] * I + [c.coeff(k).d.get(mon, Fraction(0)) for c in cs[:N]]
                    fit = _fit(target, -I, N, words, prefs, htab, colcache, ncheck=nchk)
                    if fit is None:
                        ok = False
                        break
                    res[mon] = fit
                if ok:
                    found = res
                    break
            if found is None:
                coeffs[k] = None
                method[k] = "no HPL fit up to weight %d: holonomic (see hierarchy, evaluate)" % Wmax
                continue
            fits[k] = found
            e = number(0)
            for mon, fit in found.items():
                e = e + _mon_expr(mon, syms) * _expr_of_fit(fit, z)
            coeffs[k] = e
            method[k] = "HPL ansatz fitted exactly on Taylor coefficients"
        if all(coeffs.get(k) is not None for k in range(val, order + 1)):
            trust = "numerically_crosschecked"
            if certify and numeric_dirs:
                fns = {k: _fit_to_fn(fits[k][(0,) * 0]) if fits[k] else {} for k in fits}
                if _ode_certify(data, fns, val, order):
                    trust = "symbolically_certified"
                    for k in method:
                        method[k] += "; certified: exact eps-hierarchy identity + initial data"
                else:
                    notes.append("the eps-hierarchy identity check FAILED: the fit is only crosschecked")
            elif certify:
                if _certify_symbolic(data, fits, val, order):
                    trust = "symbolically_certified"
                    for k in method:
                        method[k] += "; certified: eps-hierarchy identity on a grid of direction values (polynomial " \
                                     "identity of bounded degree) + initial data"
                else:
                    notes.append("symbolic eps-directions: the identity is checked on the Taylor coefficients only "
                                 "(crosschecked)")
    else:
        half_base = all((2 * x0).denominator == 1 for x0, _ in data["a"] + data["b"])
        res = None
        if half_base:
            from . import eps_algebraic
            res = eps_algebraic.expand(data, val, order, syms, max_weight=max_weight, certify=certify)
        if res is not None:
            mp, sigma = res["map"], res["sigma"]
            u = mp.u_expr(z)
            uS = api.symbol("u")
            change = (uS, u)
            ucoeffs = {}
            for k in range(val, order + 1):
                if k not in res["fits"]:
                    coeffs[k] = None
                    method[k] = "holonomic: beyond the size limit of the ansatz (see notes; evaluate)"
                    continue
                f = res["fits"][k]
                eu = number(0)
                for mon, fit in f.items():
                    eu = eu + _mon_expr(mon, syms) * eps_algebraic.fit_expr(fit, mp, uS)
                if sigma:
                    eu = api.sqrt(1 - z) * eu
                ucoeffs[k] = eu
                coeffs[k] = api.substitute(eu, {uS: u})
                method[k] = (f"G-polylogarithm ansatz in u (letters {', '.join(str(a) for a in mp.letters)}) fitted "
                             "exactly on Taylor coefficients")
            trust = res["trust"]
            if trust == "symbolically_certified":
                for k in res["fits"]:
                    method[k] += "; certified: exact eps-hierarchy identity in u + initial data"
            if len(res["fits"]) < order - val + 1:
                trust = "holonomic"           # some coefficients only numerically (the found ones keep `method`)
            notes.extend(res["notes"])
            notes.append("half-integer base points: coefficients on the double cover (Kalmykov-Ward-Yost); "
                         "u_coefficients holds them in the variable u")
        else:
            notes.append("half-integer (non-integer) base points: holonomic answer (no polylogarithmic form found "
                         "with the letters of the sqrt(z), sqrt(1 - z), sqrt(z (1 - z)) covers, e.g. an elliptic "
                         "family, or a non-half-integer base point)")
            for k in range(val, order + 1):
                coeffs[k] = None
                method[k] = "holonomic: the eps-hierarchy with certified numerics (evaluate)"
    exp = EpsilonExpansion(F, eps, z, order, val, coeffs, method, trust, (P_ops, Q_ops), data, notes)
    if not integer_base and res is not None:
        exp.change = change
        exp.u_coefficients = ucoeffs
        exp.algebraic_map = res["map"].name
        exp._algebraic = res
    if numeric_z is not None:
        exp = _at_point(exp, numeric_z)
    return exp


def _at_point(exp: EpsilonExpansion, z0) -> EpsilonExpansion:
    """Substitute a numeric z; at z = 1 the regularized limit of the HPLs (MZVs) with zeta_reduce."""
    z = exp.variable
    out = {}
    one = _is0(_simp(_as_expr(z0) - 1))
    alg = getattr(exp, "_algebraic", None)
    q0 = qqi(_as_expr(z0))
    on_cut = alg is not None and alg["map"].name != "y" and q0 is not None and q0.im == 0 and q0.re > 1
    if on_cut:
        exp.notes.append(f"z = {z0} lies on the cut (1, oo): the closed forms in u = u(z) hold off the cut (their "
                         "polylogarithms and square roots follow other side conventions there); the coefficients "
                         "are left to the numerics (evaluate at z - i0)")
    for k, c in exp.coefficients.items():
        if c is None or on_cut:
            out[k] = None
            continue
        if one and alg is not None:
            from . import eps_algebraic
            v = None if alg["sigma"] else eps_algebraic.limit_at_one(alg["fits"].get(k, {}), alg["map"],
                                                                      exp.data["syms"], exp.change[0])
            if v is None:
                exp.notes.append(f"no closed form at z = 1 for F_{k} (map {alg['map'].name}"
                                 + (" with the sqrt(1 - z) factor)" if alg["sigma"] else ")"))
            out[k] = v
        elif one:
            out[k] = _limit_at_one(c, z)
        else:
            out[k] = _simp(api.substitute(c, {z: _as_expr(z0)}))
    exp.coefficients = out
    exp.notes.append(f"evaluated at z = {z0}" + (" (regularized HPL limit = MZVs, reduced)" if one else ""))
    return exp


def _limit_at_one(c, z):
    """The limit z -> 1 of sum r(z) H(w; z) (convergent total): hyperint.regvalue on G-words (H(w) = (-1)^#1 G(w)),
    then zeta_reduce."""
    from ..hyperint import regvalue
    D = {}
    c = api.expand(c)
    for t in (c.args if c.kind == "add" else [c]):
        hs = [n for n in _walk(t) if n.kind == "call" and n.name == "hpl"]
        if len(hs) > 1:
            raise UnsupportedDomainError("products of HPLs are not expected here")
        if hs:
            h = hs[0]
            w = tuple(_as_expr(x) for x in h.args[1:])
            R = _simp(t / h)
            sign = (-1) ** sum(1 for x in w if _int_value(x) == 1)
        else:
            w, R, sign = (), t, 1
        D[w] = _simp(D.get(w, number(0)) + sign * R)
    v = regvalue(D, z, 1)
    return api.zeta_reduce(_simp(v))


def _walk(e):
    stack, seen = [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        yield n
        stack.extend(n.args)

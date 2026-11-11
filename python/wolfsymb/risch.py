"""Elementary integration beyond the table rules (integration plan P7, docs/plan-integration.md C2-C4).

Three stages run after the table rules of ``wolfsymb.calculus.integrate`` (through ``_int_elementary_hook``):

1. **Risch-Norman** (parallel integration; Bronstein's "poor man's integrator"): the integrand is written in
   a tower of kernels (x; exp, log; tan(w/2) or tan(w) for the trigonometric functions; atan), and the
   antiderivative is sought as U/V + sum c_i log(p_i) (+ scaled arctangents for irreducible quadratics),
   with V and the p_i read off the denominator and U of bounded degree: one linear system.
2. **The transcendental Risch algorithm** (M. Bronstein, Symbolic Integration I, ch. 5-6) for towers of exp
   and log over Q(i)(x), trigonometric functions through exp(i w): Hermite reduction, the residue criterion
   (Rothstein-Trager; Lazard-Rioboo-Trager gcds over Q(i)[z]/(phi)), the polynomial part by limited
   integration (primitive case) and the Risch differential equation (hyperexponential case: weak
   normalisation, normal and special denominators, degree bounds, SPDE, the non-cancellation and
   cancellation cases). It decides: an antiderivative, or a proof that none is elementary.
3. **Special-function answers** (Liouville's theorem extended by Cherry, Knowles, Baddoura): the Risch-Norman
   ansatz with Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel S, C and Li2 terms whose arguments come from the
   integrand, plus logarithms of the linear factors of the denominator.

``integrate_elementary(g, x)`` returns an antiderivative (checked by differentiation) or None and never
raises; ``decide(f, x)`` returns an antiderivative, None, or raises NonElementaryError with the proof.
The real form: answers for real integrands are real (complex logarithms become arctangents, exp(i w) becomes
cos and sin).
"""

from __future__ import annotations

import contextvars
import time
from fractions import Fraction
from math import comb

from . import _core
from ._core import Expr
from .api import (I, add, atan, coefficients, cos, diff, exp, expand, factor, fraction, free_symbols, gcd_poly,
                  log, number, pi, rational, resultant, sin, sqrt, substitute, symbol, tan, together)
from .errors import NonElementaryError, UnsupportedDomainError, WolfSymbError

__all__ = ["integrate_elementary", "decide", "risch_integrate", "risch_norman", "has_special", "SPECIAL"]

ZERO = number(0)
ONE = number(1)

# special-function stage on/off (integrate(..., special=False) switches it off for its call)
SPECIAL = contextvars.ContextVar("wolfsymb_risch_special", default=True)


class _Undecided(Exception):
    """The algorithm reached a case it does not decide (no claim either way)."""


class _NonElem(Exception):
    """A proof that the integrand has no elementary antiderivative; the message is the proof."""


class _Unsupported(Exception):
    """The integrand is outside the transcendental tower (algebraic functions, unknown heads)."""


class _Rebase(Exception):
    """An exponential or trigonometric argument is a fractional multiple of an earlier one: restart with
    the smaller unit as the first kernel."""

    def __init__(self, seed):
        super().__init__("rebase")
        self.seed = seed


class _Inexpressible(Exception):
    """Elementary, but the logarithmic part needs roots of a polynomial of degree >= 3."""


# ---------------------------------------------------------------- expression helpers

def _fs(e: Expr) -> set:
    return set(free_symbols(e))


def _depends(e: Expr, syms) -> bool:
    return bool(_fs(e) & syms)


def _num_value(e: Expr):
    """A Fraction for a real rational number, else None."""
    if not isinstance(e, Expr) or e.kind != "number" or _core.has_imaginary(e):
        return None
    try:
        return Fraction(str(e).replace(" ", ""))
    except ValueError:
        return None


def _split_ri(e: Expr):
    """(real part, imaginary part) of an expression whose symbols are real, by conjugating its numbers."""
    c = _conj(e)
    return together((e + c) / 2), together((e - c) / (2 * I))


def _conj(e: Expr, memo=None) -> Expr:
    """The complex conjugate for real symbols: every Gaussian number conjugated (exp(i w) -> exp(-i w))."""
    if memo is None:
        memo = {}
    if e in memo:
        return memo[e]
    if e.kind == "number":
        if not _core.has_imaginary(e):
            r = e
        else:
            r = _conj_number(e)
    elif e.kind == "constant" or e.kind == "symbol" or not e.args:
        r = e
    else:
        new = [_conj(a, memo) for a in e.args]
        r = _core.rebuild(e, new) if any(n is not a for n, a in zip(new, e.args)) else e
    memo[e] = r
    return r


def _conj_number(e: Expr) -> Expr:
    from .api import im, re
    return re(e) - I * im(e)


def _has_i(e: Expr) -> bool:
    return bool(_core.has_imaginary(e))


def _factor_list(e: Expr, gaussian: bool = False):
    """(constant, [(factor, exponent)]) of an expression (exponents negative for the denominator)."""
    e = together(e)
    f = factor(e, gaussian=gaussian) if not e.is_number() else e
    const, out = ONE, []
    for a in (f.args if f.kind == "mul" else [f]):
        if a.kind == "number" or not _fs(a) and a.kind != "pow":
            const = const * a
        elif a.kind == "pow" and a.args[1].kind == "number" and _num_value(a.args[1]) is not None \
                and _num_value(a.args[1]).denominator == 1:
            if _fs(a.args[0]):
                out.append((a.args[0], int(_num_value(a.args[1]))))
            else:
                const = const * a
        else:
            if _fs(a):
                out.append((a, 1))
            else:
                const = const * a
    return const, out


# ---------------------------------------------------------------- polynomials in a main variable t

def _laurent(p: Expr, t: Expr) -> dict:
    p = together(p)
    if p == ZERO:
        return {}
    if t not in _fs(p):
        return {0: p}
    N, Dn = fraction(p)
    m = 0
    if t in _fs(Dn):
        dc = coefficients(Dn, t)
        if len(dc) != 1:
            raise ValueError("not a Laurent polynomial")
        m, Dr = next(iter(dc.items()))
    else:
        Dr = Dn
    out = {}
    for k, v in coefficients(N, t).items():
        v = together(v / Dr)
        if v != ZERO:
            out[k - m] = v
    return out


def _cl(p: Expr, t: Expr) -> list:
    """Coefficients low to high of a polynomial in t (coefficients rational in the other symbols)."""
    d = _laurent(p, t)
    if not d:
        return []
    if min(d) < 0:
        raise ValueError("not a polynomial")
    return [d.get(k, ZERO) for k in range(max(d) + 1)]


def _fromcl(cs, t: Expr) -> Expr:
    terms = [c * t ** k for k, c in enumerate(cs) if c != ZERO]
    return together(add(*terms)) if terms else ZERO


def _deg(p: Expr, t: Expr) -> int:
    d = _laurent(p, t)
    return max(d) if d else -1


def _ord(p: Expr, t: Expr) -> int:
    d = _laurent(p, t)
    return min(d) if d else 10 ** 9


def _lc(p: Expr, t: Expr) -> Expr:
    d = _laurent(p, t)
    return d[max(d)] if d else ZERO


def _pdivmod(a: Expr, b: Expr, t: Expr):
    ca, cb = _cl(a, t), _cl(b, t)
    if not cb:
        raise ZeroDivisionError("polynomial division by zero")
    db, lb = len(cb) - 1, cb[-1]
    if len(ca) <= db:
        return ZERO, together(a)
    q = [ZERO] * (len(ca) - db)
    ca = list(ca)
    for k in range(len(ca) - 1, db - 1, -1):
        if ca[k] == ZERO:
            continue
        c = together(ca[k] / lb)
        q[k - db] = c
        for j in range(db + 1):
            ca[k - db + j] = together(ca[k - db + j] - c * cb[j])
    return _fromcl(q, t), _fromcl(ca[:db], t)


def _prem(a: Expr, b: Expr, t: Expr) -> Expr:
    return _pdivmod(a, b, t)[1]


def _quo(a: Expr, b: Expr) -> Expr:
    return together(a / b)


def _monic(p: Expr, t: Expr) -> Expr:
    p = together(p)
    if p == ZERO:
        return p
    if _deg(p, t) <= 0:
        return ONE
    return together(p / _lc(p, t))


def _pgcd(a: Expr, b: Expr, t: Expr) -> Expr:
    a, b = together(a), together(b)
    if a == ZERO:
        return _monic(b, t)
    if b == ZERO:
        return _monic(a, t)
    if _deg(a, t) <= 0 or _deg(b, t) <= 0:
        return ONE
    g = gcd_poly(fraction(a)[0], fraction(b)[0])
    return _monic(g, t)


def _xgcd(a: Expr, b: Expr, t: Expr):
    """(s, g): s a = g (mod b), g = gcd(a, b) monic."""
    r0, r1, s0, s1 = together(a), together(b), ONE, ZERO
    while r1 != ZERO:
        q, r = _pdivmod(r0, r1, t)
        r0, r1 = r1, r
        s0, s1 = s1, together(s0 - q * s1)
    lc = _lc(r0, t)
    return together(s0 / lc), together(r0 / lc)


def _ext_euclid(a: Expr, b: Expr, c: Expr, t: Expr):
    """(s, u) with s a + u b = c and deg s < deg b; None when gcd(a, b) does not divide c."""
    c = together(c)
    if c == ZERO:
        return ZERO, ZERO
    if _deg(b, t) <= 0:
        return ZERO, together(c / b)
    s, g = _xgcd(a, b, t)
    q, r = _pdivmod(c, g, t)
    if r != ZERO:
        return None
    s = _prem(together(s * q), b, t)
    u, r = _pdivmod(together(c - s * a), b, t)
    if r != ZERO:
        return None
    return s, u


def _sqf(p: Expr, t: Expr) -> list:
    """Yun's square-free factorisation: [p1, p2, ...] monic, p = lc * prod p_i^i."""
    p = _monic(p, t)
    if _deg(p, t) <= 0:
        return []
    dp = diff(p, t)
    a0 = _pgcd(p, dp, t)
    b = _quo(p, a0)
    c = _quo(dp, a0)
    d = together(c - diff(b, t))
    out = []
    while _deg(b, t) > 0:
        a = _pgcd(b, d, t)
        out.append(a)
        b = _quo(b, a)
        c = _quo(d, a)
        d = together(c - diff(b, t))
    return out


_ISYM = symbol("wsRischImag")


def _gauss_to_sym(e: Expr) -> Expr:
    re_, im_ = _split_ri(expand(e))
    return expand(re_ + _ISYM * im_)


def _sym_to_gauss(e: Expr) -> Expr:
    cs = coefficients(expand(e), _ISYM)
    return together(add(*[c * I ** k for k, c in cs.items()])) if cs else ZERO


_KATOMS = [symbol(f"wsRischK{i}") for i in range(64)]


def _const_atoms(e: Expr):
    """Constant atoms (exp(2 I), cos(1), pi, sqrt(2), ...): nodes without free symbols that are not numbers."""
    out, stack, seen = [], [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind in ("call", "constant", "pow") and not _fs(n) and n.kind != "number":
            out.append(n)
            continue
        stack.extend(n.args)
    return out


_RES_LIMIT2 = 1_600_000_000_000_000      # (4e7)^2: the resultant size bound below, squared (integers only)
_RES_TRACE = None                         # a list: every guarded resultant appends (m, N, leaves p, leaves q)


def _res_guard(pn: Expr, qn: Expr, t: Expr):
    """Raise _Undecided before a resultant whose FLINT call would run for minutes or gigabytes (it cannot be
    interrupted): m^4 sqrt(N L_max (L_min + 1)) >= 4e7, m the larger degree in t, N the product over the other
    symbols (not z) of the degree bound m_p deg_v(q) + m_q deg_v(p) + 1 of the resultant, L the leaf counts. Fitted on
    ~2500 resultants of the fuzz (fast ones stay below 3.5e7, the slow ones from 4.8e7); the 51 fuzz hangs, which ran
    for 10 s up to several minutes and 2 GB, are all above it."""
    others = sorted((_fs(pn) | _fs(qn)) - {t, _Z}, key=str)
    syms = [t] + others

    def degs(e):
        if not _fs(e) & set(syms):
            return [0] * len(syms)
        ks = list(coefficients(e, syms))
        return [max(k[i] for k in ks) for i in range(len(syms))] if ks else [0] * len(syms)
    dp, dq = degs(pn), degs(qn)
    mp, mq = dp[0], dq[0]
    m = max(mp, mq)
    n = 1
    for i in range(1, len(syms)):
        n *= mp * dq[i] + mq * dp[i] + 1
    lp, lq = _core.leaf_count(pn), _core.leaf_count(qn)
    if _RES_TRACE is not None:
        _RES_TRACE.append((m, n, lp, lq))
    if m ** 8 * n * max(lp, lq) * (min(lp, lq) + 1) >= _RES_LIMIT2:
        raise _Undecided("resultant too large (degree bound)")


def _res(p: Expr, q: Expr, t: Expr) -> Expr:
    """The resultant in t (coefficients rational in the other symbols, Gaussian numbers allowed)."""
    pn, qn = fraction(together(p))[0], fraction(together(q))[0]
    atoms = _const_atoms(pn) + [a for a in _const_atoms(qn) if a not in _const_atoms(pn)]
    if atoms:
        from .api import replace
        m = list(zip(atoms, _KATOMS))
        for a, k in m:
            pn, qn = replace(pn, a, k), replace(qn, a, k)
        r = _res(pn, qn, t)
        return together(substitute(r, {k: a for a, k in m}))
    _res_guard(pn, qn, t)
    if _has_i(pn) or _has_i(qn):
        return _sym_to_gauss(resultant(_gauss_to_sym(pn), _gauss_to_sym(qn), t))
    return together(resultant(pn, qn, t))


def _alg_gcd(A: Expr, B: Expr, t: Expr, phi: Expr, z: Expr, tick=None) -> Expr:
    """gcd(A, B) in (K[z]/(phi))[t], phi irreducible; monic in t, coefficients reduced modulo phi."""
    def red(e):
        if tick is not None:
            tick()
        return _prem(together(e), phi, z)

    def inv(e):
        s, g = _xgcd(e, phi, z)
        return together(s / g)

    def coeffs(p):
        cs = [red(c) for c in _cl(p, t)]
        while cs and cs[-1] == ZERO:
            cs.pop()
        return cs
    a, b = coeffs(A), coeffs(B)
    while b:
        il = inv(b[-1])
        while len(a) >= len(b) and a:
            c = red(a[-1] * il)
            sh = len(a) - len(b)
            for j in range(len(b)):
                a[sh + j] = red(a[sh + j] - c * b[j])
            while a and a[-1] == ZERO:
                a.pop()
        a, b = b, a
    il = inv(a[-1])
    return _fromcl([red(c * il) for c in a], t)


# ---------------------------------------------------------------- the differential field (tower)

class _Kernel:
    __slots__ = ("kind", "sym", "arg", "deriv", "orig", "group", "unit", "half", "out", "aux", "ns", "hyp", "pure")

    def __init__(self, kind, sym, arg, deriv, orig):
        self.kind, self.sym, self.arg, self.deriv, self.orig = kind, sym, arg, deriv, orig
        self.group = None      # log kernels: [(factor, exponent)] of the argument over Q(i)
        self.unit = None       # tan kernels: the unit angle w (orig) and whether T = tan(w/2)
        self.half = True
        self.out = None        # special kernels: the output expression
        self.aux = None        # tan kernels with T = tan(w): the auxiliary cos(w) symbol
        self.ns = set()        # tan kernels: the multiples n of the unit in sin(n w), cos(n w)
        self.hyp = False       # exp kernels made from sinh, cosh, ...
        self.pure = False      # log kernels: orig = log of arg itself (no exp factor was split off)


class _Tower:
    def __init__(self, x: Expr):
        self.x = x
        self.kernels = []
        self.symset = {x}
        self.const_ok = True    # decisions are trustworthy (no algebraic constant atoms replaced)
        self.cexp = []          # [(c, symbol)]: exp(c) for constants c
        self.bcs = []           # [(symbol, orig)]: tracked branch constants (W11-3), orig = log(u) - back(M)

    def add(self, k: _Kernel) -> _Kernel:
        self.kernels.append(k)
        self.symset.add(k.sym)
        return k

    @property
    def syms(self):
        return [self.x] + [k.sym for k in self.kernels]

    def D(self, e: Expr) -> Expr:
        e = together(e)
        fs = _fs(e)
        r = diff(e, self.x) if self.x in fs else ZERO
        for k in self.kernels:
            if k.sym in fs:
                r = r + k.deriv * diff(e, k.sym)
        return together(r)

    def is_const(self, e: Expr) -> bool:
        return not (_fs(e) & self.symset)

    def level(self, e: Expr) -> int:
        fs = _fs(e)
        for i in range(len(self.kernels), 0, -1):
            if self.kernels[i - 1].sym in fs:
                return i
        return 0

    def t(self, k: int) -> Expr:
        return self.x if k == 0 else self.kernels[k - 1].sym

    def const_exp(self, c0: Expr) -> Expr:
        """exp(c0) for a constant c0 as a power of a constant symbol, so that exp(2 I) = exp(I)^2 is known
        to the polynomial algorithms (a fractional power relation makes decisions untrusted)."""
        for base, sym in self.cexp:
            q = _num_value(together(c0 / base))
            if q is not None:
                if q.denominator == 1:
                    return sym ** int(q)
                self.const_ok = False
        if len(self.cexp) >= len(_CEXP):
            return exp(c0)
        sym = _CEXP[len(self.cexp)]
        self.cexp.append((c0, sym))
        return sym

    def back(self, e: Expr) -> Expr:
        m = {sym: exp(base) for base, sym in self.cexp}
        m.update(self.bcs)
        for k in self.kernels:
            m[k.sym] = k.out if k.kind == "special" else k.orig
        return substitute(e, m) if m else e

    def show(self, e: Expr) -> str:
        try:
            return str(self.back(together(e)))
        except Exception:  # noqa: BLE001
            return str(e)

    def field(self, k: int) -> str:
        gens = ", ".join(str(self.kernels[i].orig) for i in range(k))
        return f"Q(i)({self.x}{', ' + gens if gens else ''})"


_KSYMS = [symbol(f"wsRischT{i}") for i in range(64)]
_CEXP = [symbol(f"wsRischE{i}") for i in range(16)]
_AUX = [symbol(f"wsRischC{i}") for i in range(16)]
_BCS = [symbol(f"wsRischBC{i}") for i in range(16)]
_Z = symbol("wsRischZ")
_RECIP = {"sec": "cos", "csc": "sin", "sech": "cosh", "csch": "sinh"}
_TRIG = {"sin", "cos", "tan", "sec", "csc", "cot"}
_HYP = {"sinh", "cosh", "tanh", "sech", "csch", "coth"}
_BUILTIN_HEADS = {"exp", "log", "sin", "cos", "tan", "sinh", "cosh", "tanh", "atan", "atanh"}
_SUPPORTED = _BUILTIN_HEADS


_REAL_CALLS = {"exp", "sin", "cos", "sinh", "cosh", "atan", "tanh"}


def _real_expr(e: Expr) -> bool:
    """True when e is evidently real for real x and real parameters: no imaginary unit, and built from numbers,
    symbols, sums, products, integer powers, and exp, sin, cos, sinh, cosh, atan, tanh (no log or radicals)."""
    if _has_i(e):
        return False
    for n in _nodes(e):
        k = n.kind
        if k in ("number", "symbol", "constant", "add", "mul"):
            continue
        if k == "pow":
            q = _num_value(n.args[1]) if n.args[1].kind == "number" else None
            if q is not None and q.denominator == 1:
                continue
            return False
        if k == "call" and n.name in _REAL_CALLS:
            continue
        return False
    return True


class _Builder:
    """Writes an expression as a rational function of x and kernels (mode "risch": exp and log only,
    trigonometric functions through exp(i w); mode "rn": also tan and atan kernels)."""

    def __init__(self, x: Expr, mode: str, seeds=(), full_tan=frozenset(), max_kernels=24):
        self.T = _Tower(x)
        self.mode = mode
        self.memo = {}
        self.seeds = list(seeds)
        self.full_tan = full_tan          # unit angles (str) for which T = tan(w) is used
        self.max_kernels = max_kernels

    # -- kernels
    def _new(self, kind, arg, deriv_of_sym, orig):
        if len(self.T.kernels) >= self.max_kernels:
            raise _Unsupported("too many kernels")
        sym = _KSYMS[len(self.T.kernels)]
        k = _Kernel(kind, sym, arg, None, orig)
        k.deriv = together(deriv_of_sym(sym))
        return self.T.add(k)

    def _relation(self, dU: Expr, cands):
        """Rational r_j with dU = sum r_j dV_j (cands: [(dV_j, tag)]), or None."""
        if not cands:
            return None
        us = [symbol(f"wsRischR{i}") for i in range(len(cands))]
        e = together(dU - add(*[u * dv for u, (dv, _) in zip(us, cands)]))
        num = fraction(e)[0]
        syms = [s for s in self.T.syms if s in _fs(num)]
        eqs = list(coefficients(num, syms).values()) if syms else [num]
        real_eqs = []
        for q in eqs:
            a, b = _split_ri(expand(q))
            for v in (a, b):
                if v != ZERO:
                    real_eqs.append(v)
        if not real_eqs:
            return [ZERO] * len(us)
        from .algebra import solve_linear
        try:
            sol = solve_linear(real_eqs, us)
        except WolfSymbError:
            return None
        if not sol.consistent or sol.free:
            return None
        out = []
        for u in us:
            v = together(sol.get(u, ZERO))
            if _num_value(v) is None:
                return None
            out.append(v)
        return out

    def exp_kernel(self, U: Expr, u_orig: Expr) -> Expr:
        T = self.T
        U = together(U)
        if T.is_const(U):
            return exp(u_orig)
        dU = T.D(U)
        cands = [(k.deriv / k.sym, ("exp", k)) for k in T.kernels if k.kind == "exp"]
        cands += [(k.deriv, ("log", k)) for k in T.kernels if k.kind == "log"]
        rel = self._relation(dU, cands)
        if rel is not None and any(r != ZERO for r in rel):
            out, c0 = ONE, U
            for r, (_, (kind, k)) in zip(rel, cands):
                if r == ZERO:
                    continue
                q = _num_value(r)
                c0 = c0 - r * (k.arg if kind == "exp" else k.sym)
                if q.denominator != 1:
                    if kind == "log":
                        raise _Unsupported("an algebraic power")
                    raise _Rebase((k.orig.args[0], q.denominator))
                out = out * (k.sym if kind == "exp" else k.arg) ** int(q)
            c0 = together(c0)
            if not T.is_const(c0):
                raise _Unsupported("exponential relation")
            if c0 != ZERO:
                out = out * T.const_exp(c0)
            return together(out)
        return self._new("exp", U, lambda s: dU * s, exp(u_orig)).sym

    def _branch(self, u_orig: Expr, M: Expr, exact: Expr | None) -> Expr:
        """M + C for log(u_orig) = M + C, where the tower image M has dropped a constant C (locally constant on the
        real line: a positive or negative factor, a branch of the principal log). exact: C when it is known (a
        logarithm of a rational number, i pi); else C is a tracked constant whose image is log(u_orig) - back(M),
        so that the back-substituted answer differentiates to the integrand. Tracked constants are opaque
        symbols to the algorithms (const_ok False: a 'nonelementary' verdict is then not trusted, since C may be 0)."""
        T = self.T
        if exact is not None:
            return together(M + exact)
        if len(T.bcs) >= len(_BCS):
            raise _Unsupported("too many branch constants")
        sym = _BCS[len(T.bcs)]
        T.bcs.append((sym, log(u_orig) - T.back(M)))
        T.const_ok = False
        return together(M + sym)

    def _exact_log_const(self, c: Expr) -> Expr | None:
        """log(c) for a rational c != 0 as sum k log(prime) (+ i pi for c < 0), else None."""
        v = _num_value(c)
        if v is None or v == 0:
            return None
        if abs(v.numerator) >= 2 ** 31 or v.denominator >= 2 ** 31:
            return None
        return add(*_log_number(number(abs(v))), *([I * pi] if v < 0 else []))

    def log_kernel(self, U: Expr, u_orig: Expr) -> Expr:
        T = self.T
        U = together(U)
        if T.is_const(U):
            return log(u_orig)
        const, facs = _factor_list(U, gaussian=self.mode == "risch" or _has_i(U))
        exps = {k.sym: k for k in T.kernels if k.kind == "exp"}
        result, rest = ZERO, []
        exp_part, exp_real = ONE, True
        for p, e in facs:
            if T.is_const(p):
                continue
            k = next((exps[s] for s in exps if together(p / s).is_number() or T.is_const(together(p / s))), None)
            if k is not None and p.kind == "symbol":
                result = result + e * k.arg
                exp_part = exp_part * k.sym ** e
                exp_real = exp_real and _real_expr(k.orig.args[0])
                continue
            rest.append((p, e))
        if not rest:
            # log(c prod E^e) = log(c) + sum e arg for real arguments and a rational c (log(-c) = log(c) + i pi)
            return self._branch(u_orig, together(result), self._exact_log_const(together(U / exp_part)) if exp_real else None)
        # an existing kernel with the same factor group
        for k in T.kernels:
            if k.kind != "log":
                continue
            lam = _group_ratio(rest, k.group, T)
            if lam is not None:
                exact = None
                if result == ZERO and k.pure and _num_value(lam) == 1:      # log(c A) = log(c) + log(A) for c > 0
                    c = together(U / k.arg)
                    if T.is_const(c) and (_num_value(c) or 0) > 0:
                        exact = self._exact_log_const(c)
                return self._branch(u_orig, together(result + lam * k.sym), exact)
        overlap = any(_group_ratio([(p, 1)], [(q, 1)], T) is not None
                      for k in T.kernels if k.kind == "log" for (q, _) in k.group for (p, _) in rest)
        if not overlap:
            if result == ZERO:
                arg, orig = U, log(u_orig)
            else:
                arg = together(const * _prod(rest))
                # exact on the real line: log(u) = result + theta holds only up to 2 pi i n(x) for the principal
                # log of arg (the branch constant would multiply the polynomial coefficients of theta)
                orig = log(u_orig) - T.back(result)
            k = self._new("log", arg, lambda s: T.D(arg) / arg, orig)
            k.group = rest
            k.pure = result == ZERO
            return together(result + k.sym)
        # split: one kernel per factor
        for p, e in rest:
            hit = None
            for k in T.kernels:
                if k.kind == "log" and len(k.group) == 1 and _group_ratio([(p, 1)], k.group, T) is not None:
                    hit = k.sym * _group_ratio([(p, 1)], k.group, T)
                    break
            if hit is None:
                if any(_group_ratio([(p, 1)], [(q, 1)], T) is not None for k in T.kernels if k.kind == "log"
                       for (q, _) in k.group):
                    raise _Unsupported("log arguments sharing factors")
                k = self._new("log", p, lambda s, p=p: T.D(p) / p, log(T.back(p)))
                k.group = [(p, 1)]
                k.pure = True
                hit = k.sym
            result = result + e * hit
        # a product of principal logs is the log of the product only up to 2 pi i n(x): tracked
        return self._branch(u_orig, together(result), None)

    # -- trigonometric kernels (mode rn)
    def _tan_group(self, U: Expr, w_orig: Expr):
        """(kernel, n, c0) with U = n * unit + c0 for a tan kernel; a new kernel when unrelated."""
        T = self.T
        dU = T.D(U)
        for k in T.kernels:
            if k.kind != "tan":
                continue
            du = T.D(k.unit[1])
            r = together(dU / du)
            q = _num_value(r)
            if q is None:
                continue
            c0 = together(U - r * k.unit[1])
            if not T.is_const(c0):
                continue
            if q.denominator != 1:
                raise _Rebase((k.unit[0], q.denominator, "tan"))
            return k, int(q), c0
        half = str(w_orig) not in self.full_tan
        if half:
            k = self._new("tan", U / 2, lambda s: dU * (1 + s ** 2) / 2, tan(w_orig / 2))
        else:
            k = self._new("tan", U, lambda s: dU * (1 + s ** 2), tan(w_orig))
            k.aux = _AUX[sum(1 for kk in T.kernels if kk.aux is not None)]
        k.unit = (w_orig, U)
        k.half = half
        return k, 1, ZERO

    def _sin_cos(self, k: _Kernel, n: int):
        """(sin(n w), cos(n w)) as rational functions of the kernel (and its cos symbol)."""
        T_ = k.sym
        if k.half:
            s1, c1 = 2 * T_ / (1 + T_ ** 2), (1 - T_ ** 2) / (1 + T_ ** 2)
        else:
            c1 = k.aux
            s1 = T_ * c1
        m = abs(n)
        cs, ss = ZERO, ZERO
        for j in range(m + 1):
            term = comb(m, j) * c1 ** (m - j) * s1 ** j
            if j % 4 == 0:
                cs = cs + term
            elif j % 4 == 1:
                ss = ss + term
            elif j % 4 == 2:
                cs = cs - term
            else:
                ss = ss - term
        if n < 0:
            ss = -ss
        return together(ss), together(cs)

    def trig_rn(self, name: str, u: Expr) -> Expr:
        U = self.conv(u)
        k, n, c0 = self._tan_group(together(U), u)
        k.ns.add(abs(n))
        s, c = self._sin_cos(k, n)
        if c0 != ZERO:
            s, c = s * cos(c0) + c * sin(c0), c * cos(c0) - s * sin(c0)
        return together({"sin": s, "cos": c, "tan": s / c, "sec": 1 / c, "csc": 1 / s, "cot": c / s}[name])

    # -- conversion
    def conv(self, e: Expr) -> Expr:
        if e in self.memo:
            return self.memo[e]
        r = self._conv(e)
        self.memo[e] = r
        return r

    def _conv(self, e: Expr) -> Expr:
        T, x = self.T, self.T.x
        if x not in _fs(e):
            if e.kind in ("number", "symbol", "constant"):
                return e
            if e.kind in ("add", "mul"):
                return together(_rebuild(e, [self.conv(a) for a in e.args]))
            if e.kind == "pow" and e.args[1].kind == "number" and _num_value(e.args[1]) is not None and \
                    _num_value(e.args[1]).denominator == 1:
                return together(self.conv(e.args[0]) ** e.args[1])
            if e.kind == "pow" and e.args[0].kind == "number":
                T.const_ok = False
            return e
        k = e.kind
        if k == "symbol":
            return e
        if k == "add":
            return together(add(*[self.conv(a) for a in e.args]))
        if k == "mul":
            r = ONE
            for a in e.args:
                r = r * self.conv(a)
            return together(r)
        if k == "pow":
            b, p = e.args
            q = _num_value(p) if p.kind == "number" else None
            if q is not None and q.denominator == 1:
                return together(self.conv(b) ** int(q))
            if q is not None or (p.kind == "number"):
                raise _Unsupported("algebraic function")
            # b^p = exp(p log b)
            return self.conv(exp(p * log(b)))
        if k != "call":
            raise _Unsupported(f"node {k}")
        name = e.name
        if not e.head.is_builtin:          # sec, csc, ... are undeclared functions in WolfSymb (1/cos is sec)
            raise _Unsupported(f"function {name}")
        if len(e.args) != 1:
            raise _Unsupported(f"function {name}")
        u = e.args[0]
        if name == "exp":
            return self.exp_kernel(self.conv(u), u)
        if name == "log":
            return self.log_kernel(self.conv(u), u)
        if name in _HYP:
            E = self.exp_kernel(self.conv(u), u)
            for kk in T.kernels:
                if kk.kind == "exp" and kk.sym == E:
                    kk.hyp = True
            s, c = (E - 1 / E) / 2, (E + 1 / E) / 2
            return together({"sinh": s, "cosh": c, "tanh": s / c, "sech": 1 / c, "csch": 1 / s, "coth": c / s}[name])
        if name in _TRIG:
            if self.mode == "rn":
                return self.trig_rn(name, u)
            E = self.exp_kernel(together(I * self.conv(u)), I * u)
            s, c = (E - 1 / E) / (2 * I), (E + 1 / E) / 2
            return together({"sin": s, "cos": c, "tan": s / c, "sec": 1 / c, "csc": 1 / s, "cot": c / s}[name])
        if name in ("atanh", "acoth"):
            U = self.conv(u if name == "atanh" else 1 / u)
            return together((self.log_kernel(1 + U, 1 + (u if name == "atanh" else 1 / u)) -
                             self.log_kernel(1 - U, 1 - (u if name == "atanh" else 1 / u))) / 2)
        if name in ("atan", "acot"):
            v = u if name == "atan" else 1 / u
            U = self.conv(v)
            if self.mode == "rn":
                for kk in T.kernels:
                    if kk.kind == "atan" and together(kk.arg - U) == ZERO:
                        return kk.sym
                k = self._new("atan", U, lambda s: T.D(U) / (1 + U ** 2), atan(v))
                return k.sym
            # atan(v) = i/2 (log(1 - i v) - log(1 + i v))
            return together(I / 2 * (self.log_kernel(1 - I * U, 1 - I * v) - self.log_kernel(1 + I * U, 1 + I * v)))
        raise _Unsupported(f"function {name}")

    def build(self, f: Expr) -> Expr:
        f = _inverse_cleanup(f)
        for seed in self.seeds:
            if len(seed) == 3:            # a tan unit
                w, L, _ = seed
                self._tan_group(together(self.conv(w / L)), w / L)
            else:
                w, L = seed
                self.conv(exp(w / L))
        F = self.conv(f)
        # tan(w) kernels: F must be even in cos(w)
        for k in self.T.kernels:
            if k.kind == "tan" and k.aux is not None:
                F = _eliminate_cos(F, k.sym, k.aux)
        return together(F)


def _rebuild(e: Expr, args) -> Expr:
    if e.kind == "add":
        return add(*args)
    if e.kind == "mul":
        r = ONE
        for a in args:
            r = r * a
        return r
    return _core.rebuild(e, args)


def _prod(facs) -> Expr:
    r = ONE
    for p, e in facs:
        r = r * p ** e
    return r


def _group_ratio(rest, group, T) -> Expr | None:
    """lam when rest = lam * group as factor lists (factors equal up to constants), else None."""
    if group is None or len(rest) != len(group):
        return None
    lam = None
    used = set()
    for p, e in rest:
        hit = None
        for i, (q, f) in enumerate(group):
            if i in used:
                continue
            r = together(p / q)
            if T.is_const(r):
                hit = (i, f)
                break
        if hit is None:
            return None
        used.add(hit[0])
        l = rational(e, hit[1]) if isinstance(e, int) and isinstance(hit[1], int) else together(e / hit[1])
        if lam is None:
            lam = l
        elif together(lam - l) != ZERO:
            return None
    return lam


class _CosOdd(Exception):
    pass


def _eliminate_cos(F: Expr, T_: Expr, C: Expr) -> Expr:
    """F(T, C) with C = cos(w), T = tan(w), even in C: C^2 = 1/(1 + T^2)."""
    if C not in _fs(F):
        return F
    n, d = fraction(together(F))
    out = []
    for p in (n, d):
        cs = coefficients(p, C) if C in _fs(p) else {0: p}
        out.append(cs)
    pars = {k % 2 for cs in out for k in cs}
    if len(pars) != 1:
        raise _CosOdd()
    shift = 1 if pars == {1} else 0
    w = 1 / (1 + T_ ** 2)
    res = []
    for cs in out:
        res.append(add(*[v * w ** ((k - shift) // 2) for k, v in cs.items()]))
    return together(res[0] / res[1])


# ---------------------------------------------------------------- the transcendental Risch algorithm

class _Log:
    """The logarithmic term sum_{phi(alpha) = 0} alpha log(S(alpha, t)) of level ``level``; ``alpha`` is the
    root when phi is linear (S then free of z)."""

    __slots__ = ("phi", "S", "alpha", "level")

    def __init__(self, phi, S, alpha, level):
        self.phi, self.S, self.alpha, self.level = phi, S, alpha, level


_USYMS = [symbol(f"wsRischU{i}") for i in range(400)]


class _Risch:
    """Bronstein's algorithm on a tower of exp and log kernels over Q(i)(x) (constants: Q(i) and the
    parameters)."""

    def __init__(self, T: _Tower, deadline: float | None = None):
        self.T = T
        self.deadline = deadline

    def _tick(self):
        if self.deadline is not None and time.monotonic() > self.deadline:
            raise _Undecided("time limit")

    def kind(self, k: int) -> str:
        return "base" if k == 0 else self.T.kernels[k - 1].kind

    def du(self, k: int) -> Expr:
        kk = self.T.kernels[k - 1]
        return together(kk.deriv / kk.sym)

    def split(self, den: Expr, k: int):
        """(special, normal) parts of a denominator: powers of t for an exponential t, else (1, den)."""
        t = self.T.t(k)
        if self.kind(k) == "exp":
            m = _ord(den, t)
            if 0 < m < 10 ** 8:
                return t ** m, together(den / t ** m)
        return ONE, den

    # -- integration
    def integrate(self, f: Expr, k: int):
        """(G, logs) with f = D(G + logs), G in K_k; raises _NonElem with the proof."""
        self._tick()
        f = together(f)
        if f == ZERO:
            return ZERO, []
        k = min(k, self.T.level(f))
        if k == 0:
            return self.int_rational(f)
        kind = self.kind(k)
        if kind not in ("exp", "log"):
            raise _Undecided(f"kernel {kind}")
        g, h, r = self.hermite(f, k)
        logs, rem = self.residue(h, k)
        p = together(r + rem)
        if kind == "log":
            G, L = self.int_prim_poly(p, k)
        else:
            G, L = self.int_exp_laurent(p, k)
        return together(g + G), logs + L

    def int_rational(self, f: Expr):
        x = self.T.x
        g, h, r = self.hermite(f, 0)
        logs, _ = self.residue(h, 0)
        P = add(*[c * x ** (kk + 1) / (kk + 1) for kk, c in _laurent(r, x).items()]) if r != ZERO else ZERO
        return together(g + P), logs

    def hermite(self, f: Expr, k: int):
        """(g, h, r): f = D g + h + r, h simple (normal square-free denominator, proper), r reduced
        (a polynomial, a Laurent polynomial in an exponential)."""
        T = self.T
        t = T.t(k)
        A, Dd = fraction(together(f))
        sp, dn = self.split(Dd, k)
        q, r = _pdivmod(A, Dd, t)
        if sp != ONE and _deg(dn, t) > 0:
            ee = _ext_euclid(dn, sp, r, t)
            if ee is None:
                raise _Undecided("partial fractions")
            B, a = ee
            fs = together(B / sp)
        elif sp != ONE:
            fs, a = together(r / Dd), ZERO
        else:
            fs, a = ZERO, r
        g, h, qq = ZERO, ZERO, ZERO
        if a != ZERO:
            lcd = _lc(dn, t)
            d, a = together(dn / lcd), together(a / lcd)
            sq = _sqf(d, t)
            for i in range(2, len(sq) + 1):
                v = sq[i - 1]
                if _deg(v, t) <= 0:
                    continue
                u = _quo(d, v ** i)
                Dv = T.D(v)
                for j in range(i - 1, 0, -1):
                    self._tick()
                    ee = _ext_euclid(together(u * Dv), v, together(-a / j), t)
                    if ee is None:
                        raise _Undecided("Hermite reduction")
                    b, c = ee
                    g = g + b / v ** j
                    a = together(-j * c - u * T.D(b))
                d = together(u * v)
            qq, rr = _pdivmod(a, d, t)
            h = together(rr / d)
        return together(g), h, together(q + qq + fs)

    def residue(self, h: Expr, k: int):
        """Rothstein-Trager / Lazard-Rioboo-Trager on a simple h: (logs, h - D(logs)) where the remainder
        lies in K_{k-1}; raises _NonElem when the residues are not constant."""
        T = self.T
        t = T.t(k)
        h = together(h)
        if h == ZERO:
            return [], ZERO
        a, d = fraction(h)
        lcd = _lc(d, t)
        d, a = together(d / lcd), together(a / lcd)
        Dd = T.D(d)
        P = together(a - _Z * Dd)
        R = together(_res(d, P, t))
        cs = _laurent(R, _Z)
        if not cs or max(cs) == 0:
            raise _Undecided("degenerate resultant")
        Rm = together(R / cs[max(cs)])
        for c in _laurent(Rm, _Z).values():
            if not T.is_const(c):
                raise _NonElem(f"residue criterion: the part {T.show(h)} has residues at the roots of "
                               f"{T.show(Rm)} = 0 (in z), which are not constant, so "
                               f"its integral is not elementary over {T.field(k)}")
        logs, rem = [], ZERO
        _, facs = _factor_list(fraction(Rm)[0], gaussian=_has_i(Rm))
        for phi, _e in facs:
            n = _deg(phi, _Z)
            if n <= 0:
                continue
            pc = _laurent(phi, _Z)
            if n == 1:
                alpha = together(-pc.get(0, ZERO) / pc[1])
                S = _pgcd(d, together(a - alpha * Dd), t)
                logs.append(_Log(phi, S, alpha, k))
                tr = alpha
            else:
                S = _alg_gcd(d, P, t, phi, _Z, self._tick)
                logs.append(_Log(phi, S, None, k))
                tr = together(-pc.get(n - 1, ZERO) / pc[n])
            if self.kind(k) == "exp":
                rem = rem - tr * _deg(S, t) * self.du(k)
        return logs, together(rem)

    def int_prim_poly(self, p: Expr, k: int):
        T = self.T
        t = T.t(k)
        G = ZERO
        while True:
            self._tick()
            cs = _cl(p, t)
            if len(cs) <= 1:
                break
            m, a = len(cs) - 1, cs[-1]
            try:
                b, c = self.limited(a, k - 1, k)
            except _NonElem as e:
                raise _NonElem(f"Liouville (primitive case): the coefficient {T.show(a)} of {T.show(t)}^{m} has "
                               f"no antiderivative b + c {T.show(t)} with b in {T.field(k - 1)} and c constant "
                               f"({e})") from None
            q0 = together(c / (m + 1) * t ** (m + 1) + b * t ** m)
            G = G + q0
            p = together(p - T.D(q0))
            if _deg(p, t) >= m:
                raise _Undecided("primitive polynomial reduction")
        p0 = cs[0] if cs else ZERO
        G0, L0 = self.integrate(p0, k - 1)
        return together(G + G0), L0

    def int_exp_laurent(self, p: Expr, k: int):
        T = self.T
        t = T.t(k)
        du = self.du(k)
        G = ZERO
        cs = _laurent(p, t)
        for i in sorted(cs, key=lambda v: -abs(v)):
            if i == 0:
                continue
            f = together(i * du)
            y = self.rde(f, cs[i], k - 1)
            if y is None:
                raise _NonElem(f"Risch differential equation: the coefficient of {T.show(t)}^{i} needs y in "
                               f"{T.field(k - 1)} with y' + ({T.show(f)}) y = {T.show(cs[i])}, and there is none")
            G = G + y * t ** i
        G0, L0 = self.integrate(cs.get(0, ZERO), k - 1)
        return together(G + G0), L0

    # -- logarithms: absorbing the ones that are kernels, limited integration
    def absorb(self, logs, maxlev: int):
        """(absorbed, rest, algebraic): the logarithms that are kernels of level <= maxlev (or arguments of
        exponential kernels) as an element of K, and the others as [factor, coefficient]."""
        T = self.T
        absorbed, rest, alg = ZERO, [], False
        for lg in logs:
            if lg.alpha is not None:
                pairs = [(lg.alpha, lg.S)]
            elif _Z not in _fs(lg.S):
                pc = _laurent(lg.phi, _Z)
                n = max(pc)
                pairs = [(together(-pc.get(n - 1, ZERO) / pc[n]), lg.S)]
            else:
                alg = True
                rest.append([lg.S, ONE])
                continue
            for alpha, S in pairs:
                _, facs = _factor_list(S, gaussian=True)
                for p, e in facs:
                    if T.is_const(p):
                        continue
                    hit = None
                    if p.kind == "symbol":
                        for i, kk in enumerate(T.kernels[:maxlev]):
                            if kk.kind == "exp" and kk.sym == p:
                                hit = kk
                    if hit is not None:
                        absorbed = absorbed + alpha * e * hit.arg
                        continue
                    for item in rest:
                        if T.is_const(together(p / item[0])):
                            item[1] = together(item[1] + alpha * e)
                            break
                    else:
                        rest.append([p, together(alpha * e)])
        rest = [it for it in rest if together(it[1]) != ZERO]
        for kk in T.kernels[:maxlev]:
            if kk.kind == "log" and rest:
                lam = _take_group(rest, kk.group, T)
                if lam is not None:
                    absorbed = absorbed + lam * kk.sym
        return together(absorbed), rest, alg

    def limited(self, a: Expr, lev: int, kidx: int | None = None):
        """(b, c) with a = D b + c D(t_kidx), b in K_lev, c constant (c = 0 without kidx); _NonElem when none."""
        T = self.T
        a = together(a)
        if a == ZERO:
            return ZERO, ZERO
        G, L = self.integrate(a, lev)
        absorbed, rest, alg = self.absorb(L, lev)
        c = ZERO
        if kidx is not None and rest:
            lam = _take_group(rest, T.kernels[kidx - 1].group, T)
            if lam is not None:
                c = lam
        if rest:
            if alg:
                raise _Undecided("algebraic residues")
            names = ", ".join(f"log({T.show(p)})" for p, _ in rest[:3])
            raise _NonElem(f"the integral of {T.show(a)} needs the new logarithm(s) {names}")
        return together(G + absorbed), c

    def int_prim_nolog(self, c: Expr, lev: int, n: int):
        """q in K_{lev-1}[t] (t primitive) of degree <= n with D q = c, or None."""
        T = self.T
        t = T.t(lev)
        q = ZERO
        while c != ZERO:
            self._tick()
            m = _deg(c, t)
            a = _lc(c, t)
            try:
                b, cc = self.limited(a, lev - 1, lev)
            except _NonElem:
                return None
            if (cc != ZERO and m + 1 > n) or m > n:
                return None
            q0 = together(cc / (m + 1) * t ** (m + 1) + b * t ** m)
            q = q + q0
            c2 = together(c - T.D(q0))
            if _deg(c2, t) >= m and c2 != ZERO:
                raise _Undecided("primitive no-log reduction")
            c = c2
        return together(q)

    # -- logarithmic derivatives
    def log_deriv(self, beta: Expr, lev: int, ws):
        """(ms, z) with beta = sum m_i w_i + D(z)/z, integers m_i, z in K_lev; None when there is none."""
        T = self.T
        beta = together(beta)
        ws = [together(w) for w in ws]
        lev = min(lev, max([T.level(beta)] + [T.level(w) for w in ws]))
        if lev == 0:
            return self.log_deriv_base(beta, ws)
        t = T.t(lev)
        kind = self.kind(lev)
        if kind not in ("exp", "log"):
            raise _Undecided("parametric logarithmic derivative")
        if any(T.level(w) >= lev for w in ws):
            return self._log_deriv_high(beta, lev, ws)
        num, den = fraction(beta)
        sp, dn = self.split(den, lev)
        if sp != ONE:
            return None
        P, r = _pdivmod(num, den, t)
        z1 = ONE
        if r != ZERO and _deg(den, t) > 0:
            hh = together(r / den)
            a, d = fraction(hh)
            lcd = _lc(d, t)
            d, a = together(d / lcd), together(a / lcd)
            if _deg(_pgcd(d, diff(d, t), t), t) > 0:
                return None
            Dd = T.D(d)
            R = together(_res(d, together(a - _Z * Dd), t))
            cs = _laurent(R, _Z)
            Rm = together(R / cs[max(cs)])
            if any(not T.is_const(c) for c in _laurent(Rm, _Z).values()):
                return None
            for phi, e in _factor_list(fraction(Rm)[0])[1]:
                if _deg(phi, _Z) != 1:
                    return None
                pc = _laurent(phi, _Z)
                v = _num_value(together(-pc.get(0, ZERO) / pc[1]))
                if v is None or v.denominator != 1:
                    return None
                z1 = z1 * _pgcd(d, together(a - int(v) * Dd), t) ** int(v)
        rest = together(beta - T.D(z1) / z1)
        cs = _laurent(rest, t)
        if any(kk != 0 for kk in cs):
            return None
        ws2 = list(ws) + ([self.du(lev)] if kind == "exp" else [])
        sub = self.log_deriv(cs.get(0, ZERO), lev - 1, ws2)
        if sub is None:
            return None
        ms, z0 = sub
        z = together(z0 * z1 * (t ** int(ms[-1]) if kind == "exp" else ONE))
        return ms[:len(ws)], z

    def _log_deriv_high(self, beta: Expr, lev: int, ws):
        """log_deriv when some w_i involve the top monomial t of K_lev: the integers of those w_i from the
        necessary conditions on beta - sum m_i w_i = Dz/z in K_lev (t an exp or log monomial): its Hermite part
        D(g) vanishes, its reduced part has no t^k (k != 0), and the residue at each irreducible normal factor q
        of the denominator is one integer k_q (theta^j coefficients vanish, the constant term equals k_q
        identically). These are linear equations over the constants in the m_i and k_q (coefficients of all
        monomials of the tower). When they fix the m_i of the high w_i, the problem returns to log_deriv with
        the lower w_i; inconsistent or non-integral: None; free integers left: undecided."""
        T = self.T
        t = T.t(lev)
        und = _Undecided("parametric logarithmic derivative (logarithmic derivatives over the top kernel)")
        hi = [i for i, w in enumerate(ws) if T.level(w) >= lev]
        lo = [i for i in range(len(ws)) if i not in hi]
        us = [symbol(f"wsRischM{i}") for i in range(len(hi))]
        parts = [self.hermite(beta, lev)] + [self.hermite(ws[i], lev) for i in hi]

        def comb(j):
            return together(parts[0][j] - add(*[u * p[j] for u, p in zip(us, parts[1:])]))
        G, H, Rr = comb(0), comb(1), comb(2)
        conds = [G]
        rc = _laurent(Rr, t) if Rr != ZERO else {}
        conds += [v for k, v in rc.items() if k != 0]
        ks = []
        if H != ZERO:
            Dn = _lcm_den([parts[0][1]] + [p[1] for p in parts[1:]])
            Dn = _monic(together(Dn), t)
            if _deg(Dn, t) > 0:
                A = together(H * Dn)
                dD = T.D(Dn)
                _, facs = _factor_list(Dn, gaussian=True)
                for q, _e in facs:
                    if _deg(q, t) <= 0:
                        continue
                    inv, g = _xgcd(_prem(dD, q, t), q, t)
                    if _deg(g, t) > 0:
                        raise und
                    rho = _cl(_prem(together(A * inv), q, t), t)
                    kq = symbol(f"wsRischQ{len(ks)}")
                    ks.append(kq)
                    for j, c in enumerate(rho):
                        conds.append(together(c - kq) if j == 0 else c)
                    if not rho:
                        conds.append(-kq)
        unknowns = us + ks
        eqs = []
        for c in conds:
            c = together(c)
            if c == ZERO:
                continue
            num = fraction(c)[0]
            if _fs(num) - set(unknowns) - T.symset:
                raise und                           # parameters: not decided here
            syms = [v for v in T.syms if v in _fs(num)]
            for q in (coefficients(num, syms).values() if syms else [num]):
                q = expand(q)
                for v in (_split_ri(q) if _has_i(q) else (q,)):
                    v = together(v)
                    if v != ZERO:
                        eqs.append(v)
        from .algebra import solve_linear
        if eqs:
            try:
                sol = solve_linear(eqs, unknowns)
            except WolfSymbError:
                raise und from None
            if not sol.consistent:
                return None
            free = set(sol.free)
        else:
            sol, free = {}, set(unknowns)
        if any(u in free for u in us):
            raise und
        ms_hi = []
        for u in us:
            v = _num_value(together(sol[u]))
            if v is None:
                raise und
            if v.denominator != 1:
                return None
            ms_hi.append(number(int(v)))
        rest = together(beta - add(*[m * ws[i] for m, i in zip(ms_hi, hi)]))
        sub = self.log_deriv(rest, lev, [ws[i] for i in lo])
        if sub is None:
            return None
        ms_lo, z = sub
        ms = [ZERO] * len(ws)
        for m, i in zip(ms_hi, hi):
            ms[i] = m
        for m, i in zip(ms_lo, lo):
            ms[i] = m
        return ms, z

    def _nu(self, f: Expr):
        """The part of f that no logarithmic derivative has: polynomial part plus D(Hermite part)."""
        g, h, r = self.hermite(f, 0)
        return together(self.T.D(g) + r)

    def log_deriv_base(self, beta: Expr, ws):
        x = self.T.x
        nb = self._nu(beta)
        ms = []
        if ws:
            nws = [self._nu(w) for w in ws]
            us = [symbol(f"wsRischM{i}") for i in range(len(ws))]
            e = together(nb - add(*[u * nw for u, nw in zip(us, nws)]))
            num = fraction(e)[0]
            eqs = [q for q in (coefficients(num, [x]).values() if x in _fs(num) else [num]) if q != ZERO]
            # the m_i are integers (real): an equation with Gaussian coefficients is two real equations
            split = []
            for q in eqs:
                if _has_i(q):
                    split += [v for v in _split_ri(expand(q)) if v != ZERO]
                else:
                    split.append(q)
            eqs = split
            if eqs:
                from .algebra import solve_linear
                sol = solve_linear(eqs, us)
                if not sol.consistent:
                    return None
                free = set(sol.free)
            else:
                sol, free = {}, set(us)
            for u, w in zip(us, ws):
                if u in free:
                    if together(w) == ZERO:
                        ms.append(ZERO)
                        continue
                    ms.append(None)
                    continue
                v = _num_value(together(sol[u]))
                if v is None or v.denominator != 1:
                    return None
                ms.append(number(int(v)))
            if any(m is None for m in ms):
                trial = [ZERO if m is None else m for m in ms]
                z = self._simple_log_deriv(together(beta - add(*[m * w for m, w in zip(trial, ws)])))
                if z is not None:
                    return trial, z
                return self._log_deriv_lattice(beta, ws, eqs, us)
        elif nb != ZERO:
            return None
        s = together(beta - add(*[m * w for m, w in zip(ms, ws)])) if ws else beta
        z = self._simple_log_deriv(s)
        if z is None:
            return None
        return ms, z

    def _log_deriv_lattice(self, beta: Expr, ws, eqs, us):
        """The parametric logarithmic derivative with several free integers (Bronstein 7.3 over Q(i)(x)):
        integers m with beta - sum m_i w_i = z'/z. With the polynomial and Hermite parts matched (eqs), the rest
        h(m) = h_beta - sum m_i h_i has simple poles; z exists iff at every irreducible factor q of the common
        denominator D (over Q(i)) the residue A(m)(theta)/D'(theta) is one rational integer (residues at conjugate
        roots of q are conjugate, and integers are fixed): its theta^j coefficients (j >= 1) vanish and its
        constant term is an integer. Together with eqs: a linear system over Z (Hermite normal form). Numbers
        only (parameters: undecided)."""
        x = self.T.x
        und = _Undecided("parametric logarithmic derivative (several free integers)")
        hs = []
        for f in [beta] + list(ws):
            g, h, r = self.hermite(f, 0)
            hs.append(together(h))
        if any(_fs(h) - {x} for h in hs) or any(_fs(q) - set(us) for q in eqs):
            raise und
        D = _lcm_den(hs)
        D = _monic(together(D), x) if _fs(D) else ONE
        rows = []                                   # (coefficients over us, constant): sum c_i u_i + c0
        integral = []

        def lin(e):
            e = together(e)
            cs = coefficients(e, us) if _fs(e) & set(us) else {tuple(0 for _ in us): e}
            row, c0 = [Fraction(0)] * len(us), Fraction(0)
            for key, v in cs.items():
                fv = _num_value(together(v))
                if fv is None or sum(key) > 1:
                    raise und
                if sum(key) == 0:
                    c0 = fv
                else:
                    row[key.index(1)] = fv
            return row, c0
        for q in eqs:
            rows.append(lin(q))
        if _deg(D, x) > 0:
            gauss = any(_has_i(h) for h in hs)
            A = [together(h * D) for h in hs]
            if any(fraction(a)[1] != ONE and _fs(fraction(a)[1]) for a in A):
                raise und
            dD = diff(D, x)
            _, facs = _factor_list(D, gaussian=gauss)
            for q, _e in facs:
                if _deg(q, x) <= 0:
                    continue
                inv, g = _xgcd(_prem(dD, q, x), q, x)
                if _deg(g, x) > 0:
                    raise und
                res = [_cl(_prem(together(a * inv), q, x), x) for a in A]
                n = _deg(q, x)
                for j in range(n):
                    expr = add(*[(res[0][j] if j < len(res[0]) else ZERO)] +
                               [-u * (r_[j] if j < len(r_) else ZERO) for u, r_ in zip(us, res[1:])])
                    re_, im_ = _split_ri(expand(expr))
                    if im_ != ZERO:
                        rows.append(lin(im_))
                    if j >= 1:
                        if re_ != ZERO:
                            rows.append(lin(re_))
                    else:
                        integral.append(lin(re_))
        sol = _integer_solution(rows, integral, len(us))
        if sol is None:
            return None
        ms = [number(v) for v in sol]
        z = self._simple_log_deriv(together(beta - add(*[m * w for m, w in zip(ms, ws)])))
        if z is None:
            raise und                               # cannot happen when the reduction is right
        return ms, z

    def _simple_log_deriv(self, s: Expr):
        """z in C(x) with s = z'/z, or None."""
        x = self.T.x
        s = together(s)
        if s == ZERO:
            return ONE
        a, d = fraction(s)
        if _deg(a, x) >= _deg(d, x):
            return None
        if _deg(_pgcd(d, diff(d, x), x), x) > 0:
            return None
        lcd = _lc(d, x)
        d, a = together(d / lcd), together(a / lcd)
        R = together(_res(d, together(a - _Z * diff(d, x)), x))
        cs = _laurent(R, _Z)
        Rm = together(R / cs[max(cs)])
        z = ONE
        for phi, e in _factor_list(fraction(Rm)[0], gaussian=_has_i(Rm))[1]:
            if _deg(phi, _Z) != 1:
                return None
            pc = _laurent(phi, _Z)
            v = _num_value(together(-pc.get(0, ZERO) / pc[1]))
            if v is None or v.denominator != 1:
                return None
            z = z * _pgcd(d, together(a - int(v) * diff(d, x)), x) ** int(v)
        return together(z)

    # -- the Risch differential equation D y + f y = g
    def rde(self, f: Expr, g: Expr, lev: int):
        self._tick()
        f, g = together(f), together(g)
        if g == ZERO:
            return ZERO
        lev = min(lev, max(self.T.level(f), self.T.level(g)))
        if f == ZERO:
            try:
                b, _ = self.limited(g, lev, None)
            except _NonElem:
                return None
            return b
        if lev == 0:
            return self.rde_base(f, g)
        if self.kind(lev) not in ("exp", "log"):
            raise _Undecided("RDE kernel")
        return self.rde_tower(f, g, lev)

    def weak_normalizer(self, f: Expr, lev: int) -> Expr:
        T = self.T
        t = T.t(lev)
        num, den = fraction(together(f))
        _, dn = self.split(den, lev)
        if _deg(dn, t) <= 0:
            return ONE
        g = _pgcd(dn, diff(dn, t), t)
        dstar = _quo(dn, g)
        d1 = _monic(_quo(dstar, _pgcd(dstar, g, t)), t)
        if _deg(d1, t) <= 0:
            return ONE
        ee = _ext_euclid(_quo(den, d1), d1, num, t)
        if ee is None:
            return ONE
        a = ee[0]
        Dd1 = T.D(d1)
        r = _res(together(a - _Z * Dd1), d1, t)
        q = ONE
        for n in self._positive_integer_roots(r):
            q = q * _pgcd(together(a - n * Dd1), d1, t) ** n
        return together(q)

    def _positive_integer_roots(self, r: Expr):
        num = fraction(together(r))[0]
        others = [s for s in _fs(num) if s in self.T.symset]
        polys = list(coefficients(num, others).values()) if others else [num]
        G = polys[0]
        for P in polys[1:]:
            G = gcd_poly(G, P)
        out = set()
        if _Z not in _fs(G):
            return []
        for p, e in _factor_list(G)[1]:
            if _deg(p, _Z) == 1:
                pc = _laurent(p, _Z)
                v = _num_value(together(-pc.get(0, ZERO) / pc[1]))
                if v is not None and v.denominator == 1 and v > 0:
                    out.add(int(v))
        return sorted(out)

    def normal_denominator(self, f: Expr, g: Expr, lev: int):
        T = self.T
        t = T.t(lev)
        _, fd = fraction(f)
        _, gd = fraction(g)
        _, dn = self.split(fd, lev)
        _, en = self.split(gd, lev)
        p = _pgcd(dn, en, t)
        h = together(_pgcd(en, diff(en, t), t) / _pgcd(p, diff(p, t), t))
        if fraction(h)[1] != ONE and _deg(fraction(h)[1], t) > 0:
            raise _Undecided("normal denominator")
        a = together(dn * h)
        b = together(dn * h * f - dn * T.D(h))
        c = together(dn * h ** 2 * g)
        _, cd = fraction(c)
        _, cn = self.split(cd, lev)
        if _deg(cn, t) > 0:
            return None
        return a, b, c, h

    def special_denominator_exp(self, a, b, c, lev):
        T = self.T
        t = T.t(lev)
        du = self.du(lev)
        nb = _ord(b, t) if b != ZERO else 10 ** 9
        nc = _ord(c, t)
        n = min(0, nc - min(0, nb))
        if nb == 0:
            alpha = together(-_laurent(b, t)[0] / _laurent(a, t)[0])
            r = self.log_deriv(alpha, lev - 1, [du])
            if r is not None:
                n = min(n, int(_num_value(r[0][0])))
        N = max(0, -nb if nb < 10 ** 8 else 0, n - nc)
        return (together(a * t ** N), together((b + n * a * du) * t ** N), together(c * t ** (N - n)),
                together(t ** (-n)))

    def bound_degree(self, a, b, c, lev) -> int:
        T = self.T
        t = T.t(lev)
        da, db, dc = _deg(a, t), _deg(b, t), _deg(c, t)
        if self.kind(lev) == "exp":
            n = max(0, dc - max(db, da))        # a constant q has D q = 0
            if da == db:
                alpha = together(-_lc(b, t) / _lc(a, t))
                r = self.log_deriv(alpha, lev - 1, [self.du(lev)])
                if r is not None:
                    n = max(n, int(_num_value(r[0][0])))
            return n
        # primitive
        if db > da:
            n = max(0, dc - db)
        elif db == da:
            n = max(0, dc - da)
            alpha = together(-_lc(b, t) / _lc(a, t))
            r = self.log_deriv(alpha, lev - 1, [])
            if r is not None:
                z = r[1]
                s = together(a * T.D(z) + b * z)
                beta = together(-_laurent(s, t).get(da - 1, ZERO) / (z * _lc(a, t))) if da >= 1 else ZERO
                try:
                    _, m = self.limited(beta, lev - 1, lev)
                except _NonElem:
                    m = None
                v = _num_value(m) if m is not None else None
                if v is not None and v.denominator == 1:
                    n = max(n, int(v))
        else:
            n = max(0, dc - da + 1)
            if db == da - 1:
                alpha = together(-_lc(b, t) / _lc(a, t))
                try:
                    _, m = self.limited(alpha, lev - 1, lev)
                except _NonElem:
                    m = None
                v = _num_value(m) if m is not None else None
                if v is not None and v.denominator == 1:
                    n = max(n, int(v))
        return n

    def spde(self, a, b, c, n, lev):
        """(b', c', m, al, be): solutions q of deg <= n of a Dq + b q = c are q = al h + be with
        D h + b' h = c', deg h <= m; None when there is none."""
        T = self.T
        t = T.t(lev)
        al, be = ONE, ZERO
        while True:
            self._tick()
            if n < 0:
                return (ZERO, ZERO, -1, al, be) if together(c) == ZERO else None
            if _deg(a, t) <= 0:
                return together(b / a), together(c / a), n, al, be
            g = _pgcd(a, b, t)
            if _deg(g, t) > 0:
                qq, rr = _pdivmod(c, g, t)
                if rr != ZERO:
                    return None
                a, b, c = _quo(a, g), _quo(b, g), qq
                if _deg(a, t) <= 0:
                    return together(b / a), together(c / a), n, al, be
            ee = _ext_euclid(b, a, c, t)
            if ee is None:
                return None
            r, zz = ee
            be = together(al * r + be)
            al = together(al * a)
            n = n - _deg(a, t)
            b, c = together(b + T.D(a)), together(zz - T.D(r))

    def poly_rde(self, b, c, n, lev):
        """q in K[t], deg <= n, with D q + b q = c (t = t_lev), or None."""
        T = self.T
        t = T.t(lev)
        c = together(c)
        if c == ZERO:
            return ZERO
        if n < 0:
            return None
        b = together(b)
        db = _deg(b, t)
        kind = self.kind(lev)
        if db >= 1:                                   # no cancellation
            q, lb = ZERO, _lc(b, t)
            while c != ZERO:
                self._tick()
                m = _deg(c, t) - db
                if n < 0 or m < 0 or m > n:
                    return None
                p = together(_lc(c, t) / lb) * t ** m
                q = q + p
                n = m - 1
                c = together(c - T.D(p) - b * p)
            return together(q)
        if kind == "exp":                             # b in K: the coefficients decouple
            du = self.du(lev)
            q = ZERO
            for i, ci in _laurent(c, t).items():
                if i < 0 or i > n:
                    return None
                y = self.rde(together(b + i * du), ci, lev - 1)
                if y is None:
                    return None
                q = q + y * t ** i
            return together(q)
        if b == ZERO:
            return self.int_prim_nolog(c, lev, n)
        r = self.log_deriv(b, lev - 1, [])
        if r is not None:
            z = r[1]
            w = self.int_prim_nolog(together(z * c), lev, n)
            return None if w is None else together(w / z)
        q = ZERO
        while c != ZERO:
            self._tick()
            m = _deg(c, t)
            if m > n:
                return None
            s = self.rde(b, _lc(c, t), lev - 1)
            if s is None:
                return None
            q = q + s * t ** m
            n = m - 1
            c = together(c - T.D(s * t ** m) - b * s * t ** m)
        return together(q)

    def rde_base(self, f: Expr, g: Expr):
        T, x = self.T, self.T.x
        q = self.weak_normalizer(f, 0)
        if q != ONE:
            f, g = together(f - T.D(q) / q), together(q * g)
        nd = self.normal_denominator(f, g, 0)
        if nd is None:
            return None
        a, b, c, h = nd
        gg = _pgcd(a, b, x)
        if _deg(gg, x) > 0:
            qq, rr = _pdivmod(c, gg, x)
            if rr != ZERO:
                return None
            a, b, c = _quo(a, gg), _quo(b, gg), qq
        da, db, dc = _deg(a, x), _deg(b, x), _deg(c, x)
        n = max(0, dc - max(db, da - 1))        # a constant q has q' = 0
        if db == da - 1:
            v = _num_value(together(-_lc(b, x) / _lc(a, x)))
            if v is not None and v.denominator == 1 and v >= 0:
                n = max(n, int(v))
        if n < 0:
            return None
        if n >= len(_USYMS):
            raise _Undecided("degree bound")
        us = _USYMS[:n + 1]
        W = add(*[u * x ** i for i, u in enumerate(us)])
        num = fraction(together(a * diff(W, x) + b * W - c))[0]
        eqs = [v for v in (coefficients(num, [x]).values() if x in _fs(num) else [num]) if v != ZERO]
        from .algebra import solve_linear
        sol = solve_linear(eqs, us)
        if not sol.consistent:
            return None
        Wv = substitute(substitute(W, dict(sol)), {u: 0 for u in us})
        return together(Wv / (h * q))

    def rde_tower(self, f: Expr, g: Expr, lev: int):
        T = self.T
        t = T.t(lev)
        q = self.weak_normalizer(f, lev)
        if q != ONE:
            f, g = together(f - T.D(q) / q), together(q * g)
        nd = self.normal_denominator(f, g, lev)
        if nd is None:
            return None
        a, b, c, h = nd
        hs = ONE
        if self.kind(lev) == "exp":
            a, b, c, hs = self.special_denominator_exp(a, b, c, lev)
        if fraction(c)[1] != ONE and _deg(fraction(c)[1], t) > 0 or fraction(b)[1] != ONE and \
                _deg(fraction(b)[1], t) > 0:
            raise _Undecided("special denominator")
        gg = _pgcd(a, b, t)
        if _deg(gg, t) > 0:
            qq, rr = _pdivmod(c, gg, t)
            if rr != ZERO:
                return None
            a, b, c = _quo(a, gg), _quo(b, gg), qq
        n = self.bound_degree(a, b, c, lev)
        sp = self.spde(a, b, c, n, lev)
        if sp is None:
            return None
        b1, c1, m, al, be = sp
        hh = self.poly_rde(b1, c1, m, lev)
        if hh is None:
            return None
        return together((al * hh + be) / (hs * h * q))

    # -- output
    def log_expr(self, lg: _Log) -> Expr:
        t = self.T.t(lg.level)
        if lg.alpha is not None:
            return lg.alpha * log(lg.S)
        pc = _laurent(lg.phi, _Z)
        if max(pc) != 2:
            try:
                from .rootsum import root_sum, root_sum_explicit
            except ImportError:
                raise _Inexpressible("RootSum") from None
            used = {str(v) for v in _fs(lg.S) | _fs(lg.phi)}
            z = symbol(next(n for n in ("t", "s", "u", "v", "w", "z") if n not in used))
            r = root_sum(substitute(lg.phi, {_Z: z}), z * log(substitute(lg.S, {_Z: z})), z)
            try:
                return root_sum_explicit(r)
            except Exception:  # noqa: BLE001
                return r
        c2, c1, c0 = pc[2], pc.get(1, ZERO), pc.get(0, ZERO)
        S = _laurent(lg.S, _Z)
        S0, S1 = S.get(0, ZERO), S.get(1, ZERO)
        disc = together(c1 ** 2 - 4 * c0 * c2)
        p = together(-c1 / (2 * c2))
        real = not (_has_i(lg.phi) or _has_i(lg.S))
        dv = _num_value(disc) if real else None
        if dv is not None and dv < 0:
            qv = together(sqrt(-disc) / (2 * c2))
            A, B = together(S0 + p * S1), together(qv * S1)
            return together(p) * log(together(A ** 2 + B ** 2)) + qv * _log_to_atan(A, B, t)
        r = sqrt(disc) / (2 * c2)
        return (p + r) * log(S0 + (p + r) * S1) + (p - r) * log(S0 + (p - r) * S1)


def _integer_solution(rows, integral, n):
    """Integers m_1..m_n with sum_i c_i m_i + c0 = 0 for (c, c0) in rows and sum_i c_i m_i + c0 in Z for
    (c, c0) in integral (rational coefficients), or None when there is none. The integral forms get integer
    unknowns k_j (sum c_i m_i - k_j = -c0); the system A z = b over Z is solved through a column Hermite form
    A U = H (U unimodular)."""
    from math import lcm
    eqs = [(list(c), c0) for c, c0 in rows]
    p = len(integral)
    full = []
    for c, c0 in eqs:
        full.append((list(c) + [Fraction(0)] * p, -c0))
    for j, (c, c0) in enumerate(integral):
        full.append((list(c) + [Fraction(-1) if k == j else Fraction(0) for k in range(p)], -c0))
    N = n + p
    A, b = [], []
    for c, rhs in full:
        L = 1
        for v in c + [rhs]:
            L = lcm(L, v.denominator)
        A.append([int(v * L) for v in c])
        b.append(int(rhs * L))
    U = [[1 if i == j else 0 for j in range(N)] for i in range(N)]

    def colop(dst, src, q):                       # column dst -= q * column src
        for row in A:
            row[dst] -= q * row[src]
        for row in U:
            row[dst] -= q * row[src]

    def swap(c1, c2):
        for row in A:
            row[c1], row[c2] = row[c2], row[c1]
        for row in U:
            row[c1], row[c2] = row[c2], row[c1]
    piv = []                                       # (row, column)
    col = 0
    for i in range(len(A)):
        if col >= N:
            break
        while True:
            nz = [c for c in range(col, N) if A[i][c] != 0]
            if not nz:
                break
            c = min(nz, key=lambda c: abs(A[i][c]))
            if c != col:
                swap(c, col)
            done = True
            for c in range(col + 1, N):
                if A[i][c] != 0:
                    colop(c, col, A[i][c] // A[i][col])
                    if A[i][c] != 0:
                        done = False
            if done:
                break
        if A[i][col] != 0:
            piv.append((i, col))
            col += 1
    y = [0] * N
    pivrow = dict(piv)
    for i in range(len(A)):
        s = b[i] - sum(A[i][c] * y[c] for c in range(N) if c not in (pivrow.get(i),))
        if i in pivrow:
            c = pivrow[i]
            if s % A[i][c] != 0:
                return None
            y[c] = s // A[i][c]
        elif s != 0:
            return None
    z = [sum(U[r][c] * y[c] for c in range(N)) for r in range(N)]
    return z[:n]


def _take_group(rest, group, T):
    """Remove from rest a multiple lam of the factor group of a log kernel; lam or None."""
    if not group:
        return None
    idx, lam = [], None
    for q, f in group:
        hit = None
        for i, (p, cf) in enumerate(rest):
            if i not in idx and T.is_const(together(p / q)):
                hit = i
                break
        if hit is None:
            return None
        l = together(rest[hit][1] / f)
        if lam is None:
            lam = l
        elif together(lam - l) != ZERO:
            return None
        idx.append(hit)
    for i in sorted(idx, reverse=True):
        rest.pop(i)
    return lam


def _log_to_atan(A: Expr, B: Expr, t: Expr) -> Expr:
    """Rioboo's conversion: a sum of arctangents of polynomials f with f' = (i log((A + iB)/(A - iB)))'
    (= -2 atan(B/A) up to a constant), continuous along the real line (Bronstein 2.8)."""
    q, r = _pdivmod(A, B, t)
    if r == ZERO:
        return 2 * atan(together(A / B))
    if _deg(A, t) < _deg(B, t):
        return _log_to_atan(together(-B), A, t)
    g = _pgcd(A, B, t)
    ee = _ext_euclid(B, together(-A), g, t)
    Dq, C = ee
    return 2 * atan(together((A * Dq + B * C) / g)) + _log_to_atan(Dq, C, t)


# ---------------------------------------------------------------- Risch-Norman (parallel integration)

_ASYMS = [symbol(f"wsRischA{i}") for i in range(1500)]
_BSYMS = [symbol(f"wsRischB{i}") for i in range(200)]


def _total_degrees(p: Expr, syms):
    cs = coefficients(p, syms) if _fs(p) & set(syms) else {tuple(0 for _ in syms): p}
    tot = max(sum(k) for k in cs)
    per = [max(k[i] for k in cs) for i in range(len(syms))]
    return tot, per


def _quadratic_term(p: Expr, T: _Tower):
    """For p = a y^2 + b y + c irreducible with constant a, b, c in one variable y: (output, derivative)
    of the scaled arctangent (or logarithm) A with D A = D y / p, else None."""
    vs = [s for s in T.syms if s in _fs(p)]
    if len(vs) != 1:
        return None
    y = vs[0]
    cs = _laurent(p, y)
    if max(cs) != 2 or min(cs) < 0 or not all(T.is_const(c) for c in cs.values()):
        return None
    a, b, c = cs[2], cs.get(1, ZERO), cs.get(0, ZERO)
    disc = together(b ** 2 - 4 * a * c)
    dv = _num_value(disc)
    if dv is None or dv == 0:
        return None
    if dv < 0:
        s = sqrt(-disc)
        out = 2 / s * atan(together((2 * a * y + b) / s))
    else:
        if Fraction(dv).numerator >= 0 and _is_square(dv):
            return None
        s = sqrt(disc)
        out = 1 / s * log(together((2 * a * y + b - s) / (2 * a * y + b + s)))
    return out, together(T.D(y) / p)


def _is_square(q: Fraction) -> bool:
    from math import isqrt
    n, d = q.numerator, q.denominator
    return n >= 0 and isqrt(n) ** 2 == n and isqrt(d) ** 2 == d


_RN_SYSTEM_LEAVES = 1_200_000   # the most leaves of the ansatz equations handed to solve_linear
_RN_MONO_CAP = 100000     # the most ansatz monomials built (the default cap keeps 360; larger caps are for callers)


def _rn_monomials(per, dgt, nlin, max_unknowns):
    """The ansatz monomials: exponent tuples with entry i <= per[i] and total <= dgt, in lexicographic order; when
    they (plus the nlin logarithm unknowns) exceed max_unknowns, the first max_unknowns - nlin by total degree
    (stable). Counted first and built degree by degree, so a tower of 20 kernels never builds the full list of
    millions of tuples (a 1.5 GB blow-up before the truncation); None when more than _RN_MONO_CAP are needed."""
    n = len(per)
    suf = [[0] * (dgt + 1) for _ in range(n + 1)]       # suf[i][s]: tuples of the variables i.. with total s
    suf[n][0] = 1
    for i in range(n - 1, -1, -1):
        for s in range(dgt + 1):
            suf[i][s] = sum(suf[i + 1][s - j] for j in range(min(per[i], s) + 1))
    total = sum(suf[0])
    if total + nlin <= max_unknowns:
        if total > _RN_MONO_CAP:
            return None
        monos = [()]
        for i in range(n):
            monos = [m + (j,) for m in monos for j in range(per[i] + 1) if sum(m) + j <= dgt]
        return monos
    keep = max_unknowns - nlin
    need = keep if keep >= 0 else max(0, total + keep)
    if need > _RN_MONO_CAP:
        return None
    out = []

    def gen(i, rem, pre):
        if i == n:
            out.append(tuple(pre))
            return
        for j in range(min(per[i], rem) + 1):
            if suf[i + 1][rem - j]:
                pre.append(j)
                gen(i + 1, rem - j, pre)
                pre.pop()
                if len(out) >= need:
                    return
    for s in range(dgt + 1):
        if len(out) >= need:
            break
        gen(0, s, [])
    return out


def _rn_solve(T: _Tower, F: Expr, deadline: float, bounds=None, extra_logs=(), max_unknowns=360):
    """Risch-Norman: an antiderivative U/V + sum c_j L_j of F (rational in T.syms) in T.syms (the L_j
    as output expressions in T.syms), or None."""
    syms = T.syms
    num, den = fraction(together(F))
    _, dfacs = _factor_list(den)
    special, normal = [], []
    for p, e in dfacs:
        if T.is_const(p):
            continue
        r = together(T.D(p) / p)
        rd = fraction(r)[1]
        g = gcd_poly(rd, p) if _fs(rd) & T.symset else ONE
        (normal if _fs(g) & T.symset else special).append((p, e))
    cden = _prod([(p, e) for p, e in special] + [(p, e - 1) for p, e in normal if e > 1])
    cands = [p for p, _ in normal] + [p for p, _ in special if not (p.kind == "symbol" and p in T.symset)]
    for k in T.kernels:
        if k.kind in ("exp", "special"):
            dd = fraction(k.deriv)[1]
        elif k.kind == "tan":
            dd = ONE
            cands.append(1 + k.sym ** 2)
        else:
            dd = fraction(k.deriv)[1]
        for p, e in _factor_list(dd)[1]:
            if not T.is_const(p):
                cands.append(p)
    cands += list(extra_logs)
    uniq = []
    for p in cands:
        if not any(T.is_const(together(p / q)) for q in uniq) and not any(
                k.kind == "log" and len(k.group or []) == 1 and T.is_const(together(p / k.group[0][0]))
                for k in T.kernels):
            uniq.append(p)
    lin = []
    for p in uniq:
        lin.append((log(p), together(T.D(p) / p)))
        qt = _quadratic_term(p, T)
        if qt is not None:
            lin.append(qt)
    tot_n, per_n = _total_degrees(num, syms)
    tot_d, per_d = _total_degrees(den, syms)
    dg = 1 + max(tot_n, tot_d)
    for attempt in range(2):
        if time.monotonic() > deadline:
            return None
        per = []
        for i, s in enumerate(syms):
            b = max(per_n[i], per_d[i]) + 1 + attempt
            if bounds and s in bounds:
                b = min(b, bounds[s])
            per.append(b)
        dgt = dg + attempt
        monos = _rn_monomials(per, dgt, len(lin), max_unknowns)
        if monos is None:               # the ansatz needs more unknowns than any solve could take
            return None
        As = _ASYMS[:len(monos)]
        Bs = _BSYMS[:len(lin)]
        # the system column by column over a common denominator L (one small together per unknown)
        Dc = T.D(cden)
        cols = []
        L = _lcm_den([F] + [d for _, d in lin] + [T.D(_mono(syms, m)) / cden for m in monos[:1]] +
                     [k.deriv for k in T.kernels] + [Dc / cden ** 2])
        L = together(L * cden ** 2)
        ok = True
        for m in monos:
            if time.monotonic() > deadline:
                return None
            mm = _mono(syms, m)
            cols.append(together((T.D(mm) * cden - mm * Dc) * L / cden ** 2))
        for _, d in lin:
            cols.append(together(d * L))
        rhs = together(F * L)
        eqmap = {}
        for u, col in zip(list(As) + list(Bs), cols):
            if fraction(col)[1] != ONE and _fs(fraction(col)[1]) & T.symset:
                ok = False
                break
            for key, v in coefficients(col, syms).items():
                eqmap.setdefault(key, []).append(u * v)
        if not ok:
            return None
        for key, v in coefficients(rhs, syms).items():
            eqmap.setdefault(key, []).append(-v)
        eqs = [add(*vs) for vs in eqmap.values()]
        eqs = [e for e in eqs if e != ZERO]
        cand = add(*[a * _mono(syms, m) for a, m in zip(As, monos)]) / cden
        from .algebra import solve_linear
        if sum(_core.leaf_count(e) for e in eqs) > _RN_SYSTEM_LEAVES:
            return None                 # the exact solve is not interruptible: beyond ~1 GB and a minute
        try:
            sol = solve_linear(eqs, list(As) + list(Bs))
        except WolfSymbError:
            return None
        if not sol.consistent:
            continue
        zero = {u: 0 for u in list(As) + list(Bs)}
        val = substitute(substitute(cand, dict(sol)), zero)
        logs = add(*[substitute(substitute(b, dict(sol)), zero) * out for b, (out, _) in zip(Bs, lin)])
        return together(val) + logs
    return None


def _lcm_den(exprs) -> Expr:
    """The lcm of the denominators of the expressions (polynomials with integer coefficients)."""
    L = ONE
    for e in exprs:
        d = fraction(together(e))[1]
        if d == ONE or not _fs(d):
            continue
        g = gcd_poly(L, d) if _fs(L) else ONE
        L = together(L * d / g)
    return L


def _mono(syms, m) -> Expr:
    r = ONE
    for s, j in zip(syms, m):
        if j:
            r = r * s ** j
    return r


# ---------------------------------------------------------------- special-function kernels

def _special_kernels(b: _Builder, F: Expr):
    """Add Ei, erf, erfi, li, Si, Ci, Shi, Chi, Fresnel and Li2 kernels (and logarithms of linear factors)
    suggested by F to the tower; returns the per-variable degree bounds of the added kernels."""
    from .api import erf, erfi, expIntegralEi, fresnelC, fresnelS, logIntegral, polyLog, sinIntegral, \
        cosIntegral, sinhIntegral, coshIntegral
    T = b.T
    x = T.x
    bounds = {}
    num, den = fraction(together(F))

    def add_kernel(out, deriv):
        if len(T.kernels) >= len(_KSYMS) - 1:
            return None
        sym = _KSYMS[len(T.kernels)]
        k = _Kernel("special", sym, None, together(deriv), out)
        k.out = out
        T.add(k)
        bounds[sym] = 1
        return k

    base = list(T.kernels)
    # exponentials: Ei(n u), erf/erfi for quadratic u
    for k in base:
        if k.kind != "exp":
            continue
        exps = set()
        for p in (num, den):
            if k.sym in _fs(p):
                exps |= set(coefficients(p, k.sym).keys())
        od = _ord(den, k.sym) if k.sym in _fs(den) else 0
        ns = {e - od for e in exps} | {e for e in exps}
        ns.discard(0)
        U = k.arg
        Uo = T.back(U)
        dU = T.D(U)
        for n in sorted(ns, key=abs)[:4]:
            add_kernel(expIntegralEi(n * Uo), dU * k.sym ** n / U)
            cs = _laurent(U, x) if _fs(U) & T.symset == {x} else {}
            if cs and max(cs) == 2 and min(cs) >= 0 and all(T.is_const(c) for c in cs.values()):
                A = together(n * cs[2])
                Bv = together(n * cs.get(1, ZERO) / (2 * A))
                C = together(n * cs.get(0, ZERO) - A * Bv ** 2)
                av = _num_value(A)
                if av is not None and av != 0:
                    s = sqrt(-A) if av < 0 else sqrt(A)
                    v = s * (x + Bv)
                    fn = erf if av < 0 else erfi
                    add_kernel(sqrt(pi) * exp(C) / (2 * s) * fn(v), k.sym ** n)
        if k.hyp:
            add_kernel(sinhIntegral(Uo), (k.sym - 1 / k.sym) / 2 * dU / U)
            add_kernel(coshIntegral(Uo), (k.sym + 1 / k.sym) / 2 * dU / U)
    # trigonometric: Si, Ci, Fresnel
    for k in base:
        if k.kind != "tan":
            continue
        w_o, W = k.unit
        dW = T.D(W)
        for n in sorted(k.ns or {1}):
            s, c = b._sin_cos(k, n)
            add_kernel(sinIntegral(n * w_o), s * dW / W)
            add_kernel(cosIntegral(n * w_o), c * dW / W)
            cs = _laurent(W, x) if _fs(W) & T.symset == {x} else {}
            if cs and set(cs) == {2} and _num_value(cs[2]) is not None and n * _num_value(cs[2]) > 0:
                a = together(n * cs[2])
                r = sqrt(2 * a) / sqrt(pi)
                add_kernel(fresnelS(r * x) / r, s)
                add_kernel(fresnelC(r * x) / r, c)
    # logarithms: li, Li2, and logs of the linear factors of the denominator
    def linear_in(p):
        for y in [x] + [kk.sym for kk in base if kk.kind == "exp"]:
            if y not in _fs(p):
                continue
            cs = _laurent(p, y)
            if set(cs) <= {0, 1} and 1 in cs and all(T.is_const(c) for c in cs.values()) and \
                    not (_fs(p) & T.symset) - {y}:
                return y, cs[1], cs.get(0, ZERO)
        return None

    def dy_over_y(y):
        return together(T.D(y) / y)
    _, dfacs = _factor_list(den)
    lin_facs = [(p, linear_in(p)) for p, e in dfacs if not T.is_const(p) and linear_in(p) is not None
                and not (p.kind == "symbol" and p in T.symset and p != x)]
    logk = [k for k in base if k.kind == "log"]
    for p, (y, g1, g0) in lin_facs:
        if any(T.is_const(together(p / kk.arg)) for kk in logk):
            continue
        k = b._new("log", p, lambda s, p=p: T.D(p) / p, log(T.back(p)))
        k.group = [(p, 1)]
        bounds[k.sym] = 1
        logk.append(k)
    for k in logk:
        th = k.sym
        if th in _fs(den):
            add_kernel(logIntegral(T.back(k.arg)), T.D(k.arg) / th)
            for n in (2, 3, 4):              # Ei(n log V): (V^n)' / (n log V) = V^(n-1) V' / log V
                add_kernel(expIntegralEi(n * T.back(k.sym)), k.arg ** (n - 1) * T.D(k.arg) / th)
        li = linear_in(k.arg)
        if li is None:
            continue
        y, al, be = li
        if be != ZERO:
            lb = log(be) if be != ONE else ZERO
            add_kernel(polyLog(2, together(-al * T.back(y) / be)), -(th - lb) * dy_over_y(y))
        for p, (y2, g1, g0) in lin_facs:
            if y2 != y:
                continue
            y0 = together(-g0 / g1)
            v0 = together(al * y0 + be)
            vv = _num_value(v0)
            if vv is None or vv <= 0:
                continue
            lv = log(v0) if v0 != ONE else ZERO
            add_kernel(polyLog(2, together(1 - T.back(k.arg) / v0)), (th - lv) * T.D(k.arg) / (v0 - k.arg))
    return bounds


# ---------------------------------------------------------------- real form and output

def _exp_i_to_trig(e: Expr) -> Expr:
    """exp(a + i b) -> exp(a) (cos b + i sin b) for real a, b (symbols real)."""
    memo = {}

    def walk(n):
        if n in memo:
            return memo[n]
        if not n.args:
            r = n
        else:
            new = [walk(a) for a in n.args]
            r = _rebuild(n, new) if any(u is not v for u, v in zip(new, n.args)) else n
            if r.kind == "call" and r.name == "exp" and _has_i(r.args[0]):
                a, b = _split_ri(expand(r.args[0]))
                r = (exp(a) if a != ZERO else ONE) * (cos(b) + I * sin(b))
        memo[n] = r
        return r
    return walk(e)


def _realify(F: Expr) -> Expr:
    """The real part of an antiderivative F of a real integrand (also an antiderivative): logarithms with
    complex coefficients or arguments become log|w| and arctangents, exp(i w) becomes cos and sin."""
    if not _has_i(F):
        return F
    F = expand(F)
    terms = F.args if F.kind == "add" else [F]
    logs, other = [], []
    for t in terms:
        c, rest = ONE, []
        for f in (t.args if t.kind == "mul" else [t]):
            if not _fs(f) or (f.kind == "number"):
                c = c * f
            else:
                rest.append(f)
        lg = [f for f in rest if f.kind == "call" and f.name == "log" and _has_i(f.args[0])]
        if len(lg) == 1 and not any(n.kind == "call" and n.name == "log" for f in rest if f is not lg[0]
                                    for n in _nodes(f)):
            w = lg[0].args[0]
            for f in rest:
                if f is not lg[0]:
                    c = c * f
            for item in logs:
                if together(item[0] - w) == ZERO:
                    item[1] = item[1] + c
                    break
            else:
                logs.append([w, c])
        else:
            other.append(t)
    out = []
    P = add(*other) if other else ZERO
    if _has_i(P):
        Pr = together((P + _conj(P)) / 2)
        b = _balanced_ratio(Pr)
        if b is None:
            Pt = _exp_i_to_trig(P)
            b = _real_simplify(together((Pt + _conj(Pt)) / 2))
        P = b
    out.append(P)
    used = set()
    for i, (w, c) in enumerate(logs):
        if i in used:
            continue
        wt = _exp_i_to_trig(w)
        wc = _conj(wt)
        a, bb = _split_ri(_exp_i_to_trig(c))
        if not _has_i(wt):
            if a != ZERO:
                out.append(a * log(w))
            continue
        mult = 1
        for j in range(i + 1, len(logs)):
            if j not in used and together(_exp_i_to_trig(logs[j][0]) - wc) == ZERO and \
                    together(logs[j][1] - _conj(c)) == ZERO:
                used.add(j)
                mult = 2
                break
        we = _conj(w)
        if a != ZERO:
            out.append(mult * a / 2 * _log_of(together(w * we)))
        if bb != ZERO:
            re_w = _real_simplify(together((w + we) / 2))
            im_w = _real_simplify(together((w - we) / (2 * I)))
            out.append(-mult * bb * atan(_real_simplify(together(im_w / re_w))))
    return add(*out)


def _realify_limited(F: Expr, seconds: float = 4.0) -> Expr:
    """_realify under a time limit (multi-angle forms can make the trigonometric simplification slow); F
    itself (complex, then not accepted for a real integrand) when it runs out."""
    r = _limited_time(lambda: _realify(F), seconds)
    return F if r is None else r


def _balanced_trig(e: Expr):
    """A real expression in exp(i r v) (one angle v, rational r) written as products of cos/sin polynomials:
    every irreducible factor p(Z) of degree d in Z = exp(i q v) as p(Z) Z^(-d/2) (real up to a constant)."""
    from .trig import exp_to_trig
    e = together(e)
    atoms = [n for n in _nodes(e) if n.kind == "call" and n.name == "exp" and _has_i(n.args[0])]
    if not atoms:
        return None
    a0 = atoms[0].args[0]
    rs = []
    for n in atoms:
        r = _num_value(together(n.args[0] / a0))
        if r is None:
            return None
        rs.append(r)
    from math import gcd
    num = 0
    den = 1
    for r in rs:
        den = den * r.denominator // gcd(den, r.denominator)
    for r in rs:
        num = gcd(num, int(r * den))
    q = Fraction(num, den)
    Z = symbol("wsRischZE")
    from .api import replace
    ez = e
    for n, r in zip(atoms, rs):
        ez = replace(ez, n, Z ** int(r / q))
    ez = together(ez)
    unit = exp(a0 * rational(q.numerator, q.denominator))
    const, flist, zpow = ONE, [], 0
    N, Dn = fraction(ez)
    for part, sgn in ((N, 1), (Dn, -1)):
        c, facs = _factor_list(part, gaussian=_has_i(part))
        const = const * c ** sgn
        for p, k in facs:
            if p == Z:
                zpow += sgn * k
                continue
            d = _deg(p, Z) if Z in _fs(p) else 0
            if d == 0:
                flist.append((p, sgn * k))
                continue
            half = exp(-a0 * rational(q.numerator * d, 2 * q.denominator))
            bal = exp_to_trig(expand(substitute(p, {Z: unit}) * half))
            bc, bf = _factor_list(bal)
            const = const * bc ** (sgn * k)
            flist += [(u, sgn * k * kk) for u, kk in bf]
            zpow += sgn * k * Fraction(d, 2)
    if zpow != 0:
        return None
    return const, flist


def _balanced_ratio(e: Expr):
    """A real rational function of exp(i r v) (one angle v) as a ratio of cos/sin polynomials: numerator and
    denominator multiplied by the powers of Z = exp(i q v) that make them self-conjugate; None otherwise."""
    from .api import replace
    from .trig import exp_to_trig
    e = together(e)
    atoms = [n for n in _nodes(e) if n.kind == "call" and n.name == "exp" and _has_i(n.args[0])]
    if not atoms:
        return None if _has_i(e) else e
    a0 = atoms[0].args[0]
    rs = []
    for n in atoms:
        r = _num_value(together(n.args[0] / a0))
        if r is None:
            return None
        rs.append(r)
    from math import gcd
    den = 1
    for r in rs:
        den = den * r.denominator // gcd(den, r.denominator)
    num = 0
    for r in rs:
        num = gcd(num, abs(int(r * den)))
    q = Fraction(num, den)
    Z = symbol("wsRischZE")
    ez = e
    for n, r in zip(atoms, rs):
        ez = replace(ez, n, Z ** int(r / q))
    if any(n.kind == "call" and n.name == "exp" and _has_i(n.args[0]) for n in _nodes(ez)):
        return None
    N, Dn = fraction(together(ez))
    parts = []
    shift = Fraction(0)
    for p, sg in ((N, 1), (Dn, -1)):
        cs = _laurent(p, Z) if Z in _fs(p) else {0: p}
        c = Fraction(min(cs) + max(cs), 2)
        shift += sg * c
        bal = add(*[v * exp(a0 * rational(q.numerator, q.denominator) * (Fraction(k) - c)) for k, v in cs.items()])
        parts.append(exp_to_trig(expand(bal)))
    if shift != 0:
        return None
    r = together(parts[0] / parts[1])
    return None if _has_i(r) else r


def _to_trig(e: Expr) -> Expr:
    """exp(i w) -> cos, sin in a rational expression (numerator and denominator separately)."""
    from .trig import exp_to_trig
    e = together(e)
    b = _balanced_ratio(e)
    if b is not None:
        return b
    n, d = fraction(e)
    return together(exp_to_trig(expand(n)) / exp_to_trig(expand(d)))


def _log_number(c: Expr) -> list:
    """[terms] of log(c) for a constant: a positive rational over its prime factors (log 4 = 2 log 2)."""
    v = _num_value(c)
    if v is None or v <= 0:
        return [log(c)] if together(c - 1) != ZERO else []
    out = []
    for n, sg in ((v.numerator, 1), (v.denominator, -1)):
        p = 2
        while n > 1 and p * p <= n:
            k = 0
            while n % p == 0:
                n //= p
                k += 1
            if k:
                out.append(sg * k * log(number(p)))
            p += 1
        if n > 1:
            out.append(sg * log(number(n)))
    return out


def _log_of(e: Expr) -> Expr:
    """log(e) for a positive real e (a squared modulus), split over its factors: sum k log(p)."""
    try:
        b = _balanced_trig(e)
    except Exception:  # noqa: BLE001
        b = None
    if b is None or _has_i(b[0] * _prod(b[1])):
        return log(_real_simplify(e))
    const, facs = b
    out = _log_number(const)
    for p, k in facs:
        out.append(k * log(p))
    return add(*out)


def _real_simplify(e: Expr) -> Expr:
    from .trig import trig_simplify
    try:
        b = _balanced_trig(e)
    except Exception:  # noqa: BLE001
        b = None
    if b is not None:
        r = b[0] * _prod(b[1])
        if not _has_i(r):
            return r
    e = _to_trig(e)
    if _core.leaf_count(e) > 300:           # trig_simplify is one uninterruptible kernel call on large forms
        return e
    s = _safe_any(lambda: _limited_time(lambda: trig_simplify(e), 1.5))
    if s is not None and _core.leaf_count(s) <= _core.leaf_count(e):
        e = s
    return e


def _safe_any(fn):
    try:
        return fn()
    except Exception:  # noqa: BLE001
        return None


def _tidy(F: Expr, x: Expr) -> Expr:
    """A compact equivalent form (the smallest of a few rewritings)."""
    from .api import simplify
    from .trig import trig_simplify
    if F.kind == "add":                             # additive constants are not part of an antiderivative
        F = add(*[t for t in F.args if x in _fs(t)])
    F = _merge_logs(_inverse_cleanup(F), x)
    cands = [F]
    if _core.leaf_count(F) > 400:            # simplify and trig_simplify are single kernel calls: no time limit
        return F
    for fn in (together, simplify):
        try:
            cands.append(fn(F))
        except Exception:  # noqa: BLE001
            pass
    if any(n.kind == "call" and n.name in ("tan", "sin", "cos") for n in _nodes(F)):
        try:
            cands.append(trig_simplify(F))
        except Exception:  # noqa: BLE001
            pass
    return min(cands, key=_core.leaf_count)


def _merge_logs(F: Expr, x: Expr) -> Expr:
    """c1 log(u) + c2 log(k u) with constant c1, c2, k -> (c1 + c2) log(u) (the rest is a constant)."""
    if F.kind != "add":
        return F
    logs, rest = [], []
    for t in F.args:
        c, f = ONE, []
        for a in (t.args if t.kind == "mul" else [t]):
            if x in _fs(a):
                f.append(a)
            else:
                c = c * a
        if len(f) == 1 and f[0].kind == "call" and f[0].name == "log":
            for it in logs:
                k = together(f[0].args[0] / it[0])
                if x not in _fs(k):
                    it[1] = it[1] + c
                    break
            else:
                logs.append([f[0].args[0], c])
        else:
            rest.append(t)
    return add(*rest, *[c * log(u) for u, c in logs if together(c) != ZERO])


def _inverse_cleanup(F: Expr) -> Expr:
    """tan(atan(u)) -> u (from tan kernels whose angle is an arctangent)."""
    from .api import replace
    for n in list(_nodes(F)):
        if n.kind == "call" and n.name == "tan" and n.args[0].kind == "call" and n.args[0].name == "atan":
            F = replace(F, n, n.args[0].args[0])
    return F


def _algebraic_table(outer: str, inner: str, u: Expr):
    """outer(inner(u)) as an algebraic function of u (principal branches; valid for all complex u where both
    sides are defined), or None."""
    s1, s2 = sqrt(1 - u ** 2), sqrt(1 + u ** 2)
    t = {
        ("sin", "asin"): u, ("cos", "acos"): u, ("tan", "atan"): u,
        ("sin", "acos"): s1, ("cos", "asin"): s1,
        ("sin", "atan"): u / s2, ("cos", "atan"): 1 / s2,
        ("tan", "asin"): u / s1, ("tan", "acos"): s1 / u,
        ("sinh", "asinh"): u, ("cosh", "acosh"): u, ("tanh", "atanh"): u,
        ("cosh", "asinh"): s2, ("tanh", "asinh"): u / s2,
        ("sinh", "acosh"): sqrt(u - 1) * sqrt(u + 1), ("tanh", "acosh"): sqrt(u - 1) * sqrt(u + 1) / u,
        ("sinh", "atanh"): u / s1, ("cosh", "atanh"): 1 / s1,
    }
    rec = {"sec": "cos", "csc": "sin", "cot": "tan", "sech": "cosh", "csch": "sinh", "coth": "tanh"}
    if outer in rec:
        v = t.get((rec[outer], inner))
        return None if v is None else 1 / v
    return t.get((outer, inner))


def algebraic_rewrite(f, x):
    """f with trigonometric and hyperbolic functions of inverse functions written algebraically (sin(atan u) =
    u/sqrt(1 + u^2), cos(asin u) = sqrt(1 - u^2), tan(acos u) = sqrt(1 - u^2)/u, tan(atan u) = u, ...; identities
    of the principal branches) and log(exp(u)) = u for u real on the real line (u free of i and of symbols other
    than x, the real integration variable). exp(c log u) = u^c is done by the kernel. f itself when nothing
    applies."""
    f, x = _as(f), _as(x)
    memo = {}

    def walk(n):
        if n in memo:
            return memo[n]
        r = n
        if n.args and x in _fs(n):
            new = [walk(a) for a in n.args]
            r = _rebuild(n, new) if any(u is not v for u, v in zip(new, n.args)) else n
            if r.kind == "call" and len(r.args) == 1 and r.args[0].kind == "call" and len(r.args[0].args) == 1:
                inner = r.args[0]
                if r.name == "log" and inner.name == "exp":
                    u = inner.args[0]
                    if _fs(u) <= {x} and not _has_i(u):
                        r = u
                else:
                    v = _algebraic_table(r.name, inner.name, inner.args[0])
                    if v is not None:
                        r = v
        memo[n] = r
        return r
    return walk(f)


def _nodes(e: Expr):
    stack, seen = [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        yield n
        stack.extend(n.args)


def _half_angle_back(F: Expr, T: _Tower) -> Expr:
    """Terms rational in tan(w/2) or tan(w) written through sin and cos when that is shorter (through
    exponentials: trig_to_exp, together, exp_to_trig; or simplify)."""
    if not any(k.kind == "tan" for k in T.kernels):
        return F
    F = expand(F) if F.kind != "add" else F
    keep = []

    def tan_only(t):
        return any(n.kind == "call" and n.name == "tan" for n in _nodes(t)) and not any(
            n.kind == "call" and n.name not in ("tan", "sin", "cos") for n in _nodes(t))
    groups = []                                    # [cofactor, sum of tan-rational parts]
    for t in (F.args if F.kind == "add" else [F]):
        fs_ = t.args if t.kind == "mul" else [t]
        a = [u for u in fs_ if tan_only(u)]
        if not a:
            keep.append(t)
            continue
        b = ONE
        for u in fs_:
            if not tan_only(u):
                b = b * u
        for g in groups:
            if together(g[0] - b) == ZERO:
                g[1] = g[1] + _prod([(u, 1) for u in a])
                break
        else:
            groups.append([b, _prod([(u, 1) for u in a])])
    for b, r in groups:
        keep.append(b * _trig_compact(r))
    return add(*keep)


def _trig_compact(R: Expr) -> Expr:
    from .api import simplify
    from .trig import trig_to_exp
    cands = [together(R)]
    try:
        cands.append(_to_trig(trig_to_exp(R)))
    except Exception:  # noqa: BLE001
        pass
    try:
        cands.append(simplify(R))
    except Exception:  # noqa: BLE001
        pass
    return min(cands, key=_core.leaf_count)


def _check(F: Expr, f: Expr, x: Expr, seconds: float = 1.5) -> bool:
    """F' = f: numerically at sample points first (cheap rejection), then by the exact zero test of
    integrate's verifier (under a time limit; integrate repeats it)."""
    from .api import evaluate, time_limit
    from .calculus import is_zero
    from .errors import BudgetExceeded
    try:
        d = diff(F, x) - f
    except Exception:  # noqa: BLE001
        return False
    tried = 0
    for pt in (rational(37, 100), rational(113, 100), rational(-61, 100), rational(29, 10)):
        try:
            v = complex(evaluate(substitute(d, {x: pt}), backend="arb", digits=15))
            sc = complex(evaluate(substitute(f, {x: pt}), backend="arb", digits=15))
        except Exception:  # noqa: BLE001
            continue
        tried += 1
        if abs(v) > 1e-8 * max(1.0, abs(sc)):
            return False
        if tried == 2:
            break
    try:
        with time_limit(seconds):
            return is_zero(d, positive=True)
    except (BudgetExceeded, Exception):  # noqa: BLE001
        return False


# ---------------------------------------------------------------- drivers

def _build(f: Expr, x: Expr, mode: str):
    seeds, full = [], set()
    for _ in range(6):
        b = _Builder(x, mode, seeds, frozenset(full))
        try:
            return b, b.build(f)
        except _Rebase as r:
            seeds.append(r.seed)
        except _CosOdd:
            return None, None
    raise _Unsupported("rebase loop")


def _build_rn(f: Expr, x: Expr):
    """The Risch-Norman tower, with tan(w) instead of tan(w/2) when the integrand is pi-periodic in w."""
    b, F = _build(f, x, "rn")
    units = [str(k.unit[0]) for k in b.T.kernels if k.kind == "tan"]
    if not units:
        return b, F
    for u in units:
        b2 = _Builder(x, "rn", list(b.seeds), frozenset([u]))
        try:
            F2 = b2.build(f)
        except (_CosOdd, _Rebase, _Unsupported):
            continue
        b, F = b2, F2
    return b, F


_HZ = getattr(_core, "risch_hidden_zero_candidates", None)


def _relation_atoms(e: Expr, memo: dict) -> bool:
    """True when e contains a non-Symbol atom whose constants may satisfy relations the kernel does not canonicalise:
    a function call, pi, or a power with a non-integer exponent (a radical)."""
    got = memo.get(e)
    if got is not None:
        return got
    k = e.kind
    if k == "call" or k == "constant":
        r = True
    elif k == "pow" and not (e.args[1].kind == "number" and str(e.args[1]).lstrip("-").isdigit()):
        r = True
    else:
        r = any(_relation_atoms(a, memo) for a in e.args)
    memo[e] = r
    return r


def clear_hidden_zeros(f, x, seconds: float = 2.0):
    """f with every x-free sum that is zero only through a relation among constants (sin(2)^2 + cos(2)^2 - 1,
    cos(4) - 2 cos(2)^2 + 1, log(4) - 2 log(2), ...: the kernel keeps their atoms independent) replaced by 0, so that
    no exponent, denominator or leading coefficient that is really zero is used as nonzero (exp(x (log(4) - 2 log(2)))
    is exp(0) = 1, not an exponential tower). The test is the zero ladder (zerotest.is_zero); sums without
    function, pi or radical atoms are skipped. A closed constant whose zero test is undecided raises
    UnsupportedDomainError (a sum with parameters is trusted only when proved zero). f itself when nothing is replaced."""
    f, x = _as(f), _as(x)
    if f.is_number():
        return f
    if _HZ is not None and not _HZ(f, x):      # C++ filter (cpp/integrate/hiddenzero.cpp): no sum to test
        return f
    rel: dict = {}
    if not _relation_atoms(f, rel):
        return f
    from .api import mul
    from .zerotest import is_zero
    one = number(1)
    memo: dict = {}
    depends: dict = {}

    def dep(e):
        r = depends.get(e)
        if r is None:
            r = e == x or any(dep(a) for a in e.args)
            depends[e] = r
        return r

    def group_zeros(e):
        """The terms of the sum e grouped by their x-dependent part: a group of two or more terms whose
        coefficients sum to zero (x log(4) - 2 x log(2)), or the whole of an x-free sum, is dropped."""
        groups: dict = {}
        for t in e.args:
            if not dep(t):
                key, c = one, t
            elif t.kind == "mul":
                cs = [a for a in t.args if not dep(a)]
                key = mul(*[a for a in t.args if dep(a)])
                c = mul(*cs) if cs else one
            else:
                key, c = t, one
            groups.setdefault(key, []).append((t, c))
        dead, drop = set(), set()
        for key, items in groups.items():
            if len(items) < 2:
                continue
            c = add(*[c for _, c in items])
            if not _relation_atoms(c, rel):
                continue
            z = is_zero(c, seconds)
            if z is True:
                dead.add(key)
            elif z is None and not _fs(c):
                raise UnsupportedDomainError(f"integrate: cannot decide whether the constant {c} is zero")
            else:       # nonzero: the terms with atoms may still cancel among themselves (Z + 1, Z a hidden zero)
                atomic = [(t, c) for t, c in items if _relation_atoms(c, rel)]
                if len(atomic) >= 2 and len(atomic) < len(items) and is_zero(add(*[c for _, c in atomic]), seconds) is True:
                    drop.update(t for t, _ in atomic)
        if not dead and not drop:
            return e
        return add(*[t for key, items in groups.items() if key not in dead for t, _ in items if t not in drop])

    def visit(e):
        got = memo.get(e)
        if got is not None:
            return got
        out = e
        if e.args and _relation_atoms(e, rel):
            new = [visit(a) for a in e.args]
            if any(n is not a and n != a for n, a in zip(new, e.args)):
                from .api import rebuild
                out = rebuild(e, new)
            if out.kind == "add":
                out = group_zeros(out)
        memo[e] = out
        return out
    return visit(f)


def risch_integrate(f, x, deadline: float | None = None):
    """The transcendental Risch algorithm on f (exp and log towers over Q(i)(x); trigonometric functions
    through exp(i w)): ("elementary", F), ("nonelementary", proof), or ("undecided", reason). F may be
    complex (see _realify) and is not simplified. deadline: an absolute time.monotonic() value after which the
    answer is ("undecided", "time limit"); None means 30 seconds from now."""
    f, x = _as(f), _as(x)
    deadline = deadline or time.monotonic() + 30
    try:
        f = clear_hidden_zeros(f, x)
    except UnsupportedDomainError as e:
        return "undecided", str(e)
    try:
        b, F = _build(f, x, "risch")
    except _Unsupported as e:
        return "undecided", f"outside the transcendental case ({e})"
    R = _Risch(b.T, deadline)
    try:
        G, L = R.integrate(F, len(b.T.kernels))
    except _NonElem as e:
        if not b.T.const_ok:
            return "undecided", f"algebraic constants ({e})"
        proof = str(e).replace(str(_Z), "z")
        params = sorted(str(s) for s in _fs(f) - {x})
        if params:
            proof += f" (for generic values of {', '.join(params)})"
        return "nonelementary", proof
    except _Undecided as e:
        return "undecided", str(e)
    except (WolfSymbError, ZeroDivisionError, ValueError, RecursionError) as e:
        return "undecided", f"internal: {e}"
    try:
        ans = G + add(*[R.log_expr(l) for l in L]) if L else G
    except _Inexpressible as e:
        return "undecided", f"elementary; the logarithmic part needs {e}"
    return "elementary", b.T.back(ans)


def risch_norman(f, x, special: bool = False, deadline: float | None = None, max_unknowns: int = 360):
    """The Risch-Norman ansatz (with special-function kernels when ``special``): an antiderivative in T or
    None (unverified). deadline: an absolute time.monotonic() value (None: 30 seconds from now); max_unknowns caps
    the number of unknown coefficients of the ansatz."""
    f, x = _as(f), _as(x)
    deadline = deadline or time.monotonic() + 30
    try:
        f = clear_hidden_zeros(f, x)
    except UnsupportedDomainError:
        return None
    try:
        b, F = _build_rn(f, x)
    except (_Unsupported, _Rebase):
        return None
    if b is None:
        return None
    bounds = {}
    if special:
        try:
            bounds = _special_kernels(b, F)
        except (_Unsupported, WolfSymbError):
            return None
    try:
        G = _rn_solve(b.T, F, deadline, bounds, max_unknowns=max_unknowns)
    except (WolfSymbError, ZeroDivisionError, ValueError):
        return None
    if G is None:
        return None
    G = b.T.back(G)
    if _has_i(G):
        G = _realify(G)
    return _half_angle_back(G, b.T)


def _as(e):
    from .api import _as_expr
    return _as_expr(e)


_INVERSE = {"asin", "acos", "asinh", "acosh"}


def _by_parts_inverse(g: Expr, x: Expr):
    """P(x) h(u) with h an inverse trigonometric or hyperbolic function of algebraic derivative:
    Q h(u) - int Q h(u)', Q = int P."""
    from .calculus import _antiderivative, integrate as _integrate
    fs = g.args if g.kind == "mul" else [g]
    hs = [f for f in fs if f.kind == "call" and f.name in _INVERSE and x in _fs(f)]
    if len(hs) != 1:
        return None
    h = hs[0]
    P = together(g / h)
    if any(n.kind == "call" and n.name in _INVERSE for n in _nodes(P)):
        return None
    Q = _antiderivative(P, x, 3)
    if Q is None:
        return None
    try:
        rest = _integrate(together(Q * diff(h, x)), x)
    except WolfSymbError:
        return None
    return Q * h - rest


# ---------------------------------------------------------------- complex Ei and polylog answers (special stage)

def _to_exp_form(g: Expr, x: Expr):
    """g with sin, cos, sinh, cosh of x-dependent arguments written with exp; None when another x-dependent
    function than exp, a power or a symbol remains."""
    memo = {}

    def walk(n):
        if n in memo:
            return memo[n]
        if not n.args or x not in _fs(n):
            r = n
        else:
            new = [walk(a) for a in n.args]
            if any(a is None for a in new):
                memo[n] = None
                return None
            r = _rebuild(n, new) if any(u is not v for u, v in zip(new, n.args)) else n
            if r.kind == "call":
                u = r.args[0]
                if r.name == "sin":
                    r = (exp(I * u) - exp(-I * u)) / (2 * I)
                elif r.name == "cos":
                    r = (exp(I * u) + exp(-I * u)) / 2
                elif r.name == "sinh":
                    r = (exp(u) - exp(-u)) / 2
                elif r.name == "cosh":
                    r = (exp(u) + exp(-u)) / 2
                elif r.name != "exp":
                    r = None
        memo[n] = r
        return r
    return walk(g)


def _exp_terms(g: Expr, x: Expr):
    """{lam: Laurent polynomial in x} with g = sum_lam exp(lam x) P_lam(x, 1/x); lam free of x. None otherwise."""
    h = _to_exp_form(g, x)
    if h is None:
        return None
    terms = {}
    for t in (expand(h).args if expand(h).kind == "add" else [expand(h)]):
        lam, delta, c, m = ZERO, ZERO, ONE, 0
        for f in (t.args if t.kind == "mul" else [t]):
            if x not in _fs(f):
                c = c * f
            elif f.kind == "call" and f.name == "exp":
                cs = _laurent(f.args[0], x)
                if not set(cs) <= {0, 1}:
                    return None
                lam = lam + cs.get(1, ZERO)
                delta = delta + cs.get(0, ZERO)
            elif f.kind == "pow" and f.args[0].kind == "call" and f.args[0].name == "exp" and \
                    f.args[1].kind == "number" and x not in _fs(f.args[1]):
                cs = _laurent(f.args[0].args[0], x)
                if not set(cs) <= {0, 1}:
                    return None
                lam = lam + f.args[1] * cs.get(1, ZERO)
                delta = delta + f.args[1] * cs.get(0, ZERO)
            elif f == x:
                m += 1
            elif f.kind == "pow" and f.args[0] == x and f.args[1].kind == "number" and \
                    _num_value(f.args[1]) is not None and _num_value(f.args[1]).denominator == 1:
                m += int(_num_value(f.args[1]))
            else:
                return None
        lam = together(lam)
        c = c * exp(together(delta)) if delta != ZERO else c
        d = terms.setdefault(lam, {})
        d[m] = d.get(m, ZERO) + c
    return terms


def _ei_complex_answer(g: Expr, x: Expr):
    """int sum_j exp(lam_j x) x^m (m an integer, lam_j constants, also complex: sin, cos, sinh, cosh of linear
    arguments through exp) by repeated integration by parts: x^m exp(lam x), m >= 0, in closed form, x^-1
    exp(lam x) = Ei(lam x), x^-k by the reduction -exp(lam x)/((k-1) x^(k-1)) + lam/(k-1) int x^(1-k) exp(lam x).
    For a real integrand the conjugate lam's come in pairs and the result is real: exp(i w) written with cos and
    sin; Ei((1+i) x) and Ei((1-i) x) stay paired with conjugate coefficients."""
    from .api import expIntegralEi
    if _fs(g) - {x}:
        return None
    terms = _exp_terms(g, x)
    if not terms:
        return None
    out = []
    ei = 0
    for lam, ms in terms.items():
        if any(c != ZERO and not _fs(c) <= set() for c in ms.values()):
            return None
        for m, c in sorted(ms.items()):
            if c == ZERO:
                continue
            if lam == ZERO:
                out.append(c * (log(x) if m == -1 else x ** (m + 1) / (m + 1)))
                continue
            E = exp(lam * x)
            if m >= 0:
                s = ZERO
                fac = ONE
                for j in range(m + 1):
                    s = s + (-1) ** j * fac * x ** (m - j) / lam ** (j + 1)
                    fac = fac * (m - j)
                out.append(c * E * s)
            else:
                k = -m
                # int x^-k E = -E/((k-1) x^(k-1)) + lam/(k-1) int x^(1-k) E
                coef = ONE
                for kk in range(k, 1, -1):
                    out.append(-c * coef * E / ((kk - 1) * x ** (kk - 1)))
                    coef = coef * lam / (kk - 1)
                out.append(c * coef * expIntegralEi(lam * x))
                ei += 1
    if not ei:
        return None
    F = add(*out)
    if _has_i(F) and not _has_i(g):
        F = _exp_i_to_trig_expr(F)
    return F


def _exp_i_to_trig_expr(F: Expr) -> Expr:
    """exp(i w) -> cos w + i sin w and the parts re-collected, Ei terms untouched; real for real x when F is."""
    F = expand(_exp_i_to_trig(F))
    terms = F.args if F.kind == "add" else [F]
    ei = [t for t in terms if any(n.kind == "call" and n.name == "expIntegralEi" for n in _nodes(t))]
    rest = [t for t in terms if t not in ei]
    R = add(*rest) if rest else ZERO
    if _has_i(R):
        R = _real_simplify(together((R + _conj(R)) / 2))
    else:
        R = together(R)
    return R + add(*ei) if ei else R


def _li(p: int, z: Expr) -> Expr:
    from .api import polyLog
    if p == 0:
        return together(z / (1 - z))
    return polyLog(p, z)


def _phi(m: int, p: int, z: Expr, t: Expr, inverted: bool) -> Expr:
    """int log(t)^m Li_p(z)/t dt where z is t times a constant (direct) or a constant over t (inverted)."""
    terms = []
    fac = 1
    for j in range(m + 1):
        s = fac * log(t) ** (m - j) * _li(p + 1 + j, z) if m - j else fac * _li(p + 1 + j, z)
        terms.append(-s if inverted else (s if j % 2 == 0 else -s))
        fac *= (m - j)
    return add(*terms)


def _log_over_linear(n: int, t: Expr, c: Expr, inverted: bool) -> Expr:
    """int log(t)^n/(t - c) dt (c a nonzero constant) as polylogarithms of t/c (inverted: of c/t). Exact
    derivative identities on the principal branches."""
    if not inverted:
        return log(t) ** n * log(1 - t / c) + n * _phi(n - 1, 1, t / c, t, False)
    return log(t) ** (n + 1) / (n + 1) + _phi(n, 0, c / t, t, True)


def _linear_parts(L: Expr, x: Expr):
    """(a, b) with L = a x + b, a != 0 constants, or None."""
    try:
        cs = _laurent(L, x)
    except ValueError:
        return None
    if set(cs) - {0, 1} or 1 not in cs or _fs(L) - {x}:
        return None
    return cs[1], cs.get(0, ZERO)


def _polylog_term(t: Expr, x: Expr, inverted: bool):
    """The antiderivative of one product term in polylogarithms, or None. Shapes: kappa log(L)^n/(x - p)
    (L linear in x), kappa log(l x)^m Li_k(lam x)/x and kappa log(l x)^m log(1 - lam x)/x."""
    def intval(e):
        v = _num_value(e) if isinstance(e, Expr) and e.kind == "number" else None
        return int(v) if v is not None and v.denominator == 1 else None
    logs, pls, rest = [], [], ONE
    for f in (t.args if t.kind == "mul" else [t]):
        if x not in _fs(f):
            rest = rest * f
            continue
        base, e = f, 1
        if f.kind == "pow" and intval(f.args[1]) and intval(f.args[1]) > 0 and \
                f.args[0].kind == "call" and f.args[0].name in ("log", "polyLog"):
            base, e = f.args[0], intval(f.args[1])
        if base.kind == "call" and base.name == "log":
            logs.append((base.args[0], e))
        elif base.kind == "call" and base.name == "polyLog" and e == 1:
            pls.append(base)
        else:
            rest = rest * f
    if not logs and not pls:
        return None
    Nm, Dn = fraction(together(rest))
    if x in _fs(Nm) or x not in _fs(Dn):
        return None
    lin = _linear_parts(Dn, x)
    if lin is None:
        return None
    kappa = together(Nm / lin[0])                    # rest = kappa / (x - p)
    p = together(-lin[1] / lin[0])
    one_log = len(logs) == 1 and not pls and logs[0][1] == 1 and _linear_parts(logs[0][0], x) is not None and \
        together(_linear_parts(logs[0][0], x)[1] - ONE) == ZERO
    if p == ZERO and (pls or len(logs) >= 2 or one_log):
        ls = [lg for lg in logs if (_linear_parts(lg[0], x) or (0, 1))[1] == ZERO]
        others = [lg for lg in logs if lg not in ls]
        if len(ls) > 1 or len(pls) + len(others) != 1:
            return None
        if pls:
            k, z = intval(pls[0].args[0]), pls[0].args[1]
            lp = _linear_parts(z, x)
            if k is None or k < 1 or lp is None or lp[1] != ZERO:
                return None
        else:
            o, e = others[0]
            lp = _linear_parts(o, x)
            if e != 1 or lp is None or together(lp[1] - ONE) != ZERO:
                return None
            z, k, kappa = together(1 - o), 1, -kappa          # log(1 - z) = -Li_1(z)
        t0, m = (ls[0][0], ls[0][1]) if ls else (x, 0)
        return kappa * _phi(m, k, z, t0, False)
    if len(logs) == 1 and not pls:
        L, n = logs[0]
        lp = _linear_parts(L, x)
        if lp is None:
            return None
        c = together(lp[0] * p + lp[1])
        if c == ZERO:
            return kappa * log(L) ** (n + 1) / (n + 1)
        if _fs(c):
            return None
        return kappa * _log_over_linear(n, L, c, inverted)
    return None


def _real_fraction(F: Expr, f: Expr, x: Expr) -> int:
    """How many sample points of the real domain of f give a real value of F."""
    from .api import evaluate
    n = 0
    for p, q in ((-9, 10), (-2, 5), (1, 5), (7, 10), (13, 10), (5, 2), (19, 4)):
        pt = rational(p, q)
        try:
            fv = complex(evaluate(substitute(f, {x: pt}), backend="arb", digits=15))
            if fv.imag != 0:
                continue
            v = complex(evaluate(substitute(F, {x: pt}), backend="arb", digits=15))
        except Exception:  # noqa: BLE001
            continue
        if abs(v.imag) <= 1e-9 * max(1.0, abs(v)):
            n += 1
    return n


def _polylog_answer(g: Expr, x: Expr):
    """(F, rest): F the antiderivative of the polylogarithmic part of g (iterated integrals with one pole:
    log(L)^n/(x - p) with L linear, Li_k(l x)/x with powers of log(l x), log(l x)^m log(1 - lam x)/x), rest the
    other terms of g (unintegrated). int log(x)^2/(1 - x) = -log(x)^2 log(1 - x) - 2 log(x) Li2(x) + 2 Li3(x),
    int Li2(x)/x = Li3(x). For L(p) > 0 two forms exist (polylogarithms of L/L(p) and of L(p)/L); the one real
    on more sample points wins. None when no term is of these shapes."""
    if _fs(g) - {x}:
        return None
    ge = expand(g)
    terms = ge.args if ge.kind == "add" else [ge]
    cands = []
    for inverted in (False, True):
        out, rest = [], []
        for t in terms:
            r = _polylog_term(t, x, inverted)
            if r is None:
                rest.append(t)
            else:
                out.append(r)
        if not out:
            return None
        cands.append((add(*out), add(*rest) if rest else ZERO))
        if inverted is False and not any(_polylog_term(t, x, True) != _polylog_term(t, x, False) for t in terms):
            break
    if len(cands) == 1:
        return cands[0]
    scored = [(_real_fraction(F, g - R, x), -k, F, R) for k, (F, R) in enumerate(cands)]
    best = max(scored, key=lambda s: s[:2])
    return best[2], best[3]


_CACHE: dict = {}
_BUSY: set = set()


def _run(g: Expr, x: Expr, special: bool, budget: float = 20.0, light: bool = False):
    """(antiderivative or None, proof or None); light: a subproblem of the rules (small Risch-Norman
    systems; only the Risch algorithm for the rules' substitution variables)."""
    deadline = time.monotonic() + budget
    caps = 120 if light else 360
    if light and x.kind == "symbol" and x.name.startswith("wsSubst"):
        status, val = risch_integrate(g, x, deadline)
        if status == "elementary":
            try:
                Fr = _realify_limited(val) if _has_i(val) and not _has_i(g) else val
            except (WolfSymbError, ValueError, ZeroDivisionError):
                Fr = val
            if (_has_i(g) or not _has_i(Fr)) and _check(Fr, g, x):
                return _tidy(Fr, x), None
        return None, (val if status == "nonelementary" else None)
    heads = {n.name for n in _nodes(g) if n.kind == "call" and x in _fs(n)}
    if special and "polyLog" in heads:
        return _special_fallback(g, x, deadline), None
    if not heads <= (_SUPPORTED | _INVERSE):
        return None, None
    if heads & _INVERSE:
        F = _by_parts_inverse(g, x)
        return (F, None) if F is not None and _check(F, g, x) else (None, None)
    trig = bool(heads & (_TRIG | {"atan"}))
    found = []
    status, val = risch_integrate(g, x, deadline)
    proof = None
    if status == "elementary":
        try:
            Fr = _realify_limited(val) if _has_i(val) and not _has_i(g) else val
        except (WolfSymbError, ValueError, ZeroDivisionError):
            Fr = val
        for cand in ((Fr,) if not _has_i(g) and not _has_i(Fr) else ()) + ((val,) if _has_i(g) else ()):
            if _check(cand, g, x):
                found.append(_tidy(cand, x))
                break
    elif status == "nonelementary":
        proof = val
    if status == "nonelementary" and not light:      # a cross-check of the proof: a small ansatz must fail
        F = _safe(lambda: _limited_time(lambda: risch_norman(g, x, deadline=deadline, max_unknowns=120),
                                        min(2.0, deadline - time.monotonic())))
        if F is not None and _check(F, g, x):
            found.append(_tidy(F, x))
            proof = None
    if status != "nonelementary" and (trig or not found):
        left = deadline - time.monotonic()
        F = _limited_time(lambda: _safe(lambda: risch_norman(g, x, deadline=deadline, max_unknowns=caps)),
                          min(left, 4.0) if found else left * 0.6)
        if F is not None and _check(F, g, x):
            found.append(_tidy(F, x))
    if found:
        return min(found, key=_core.leaf_count), None
    if special and time.monotonic() < deadline:
        F = _limited_time(lambda: _safe(lambda: risch_norman(g, x, special=True, deadline=deadline,
                                                             max_unknowns=caps)),
                          deadline - time.monotonic())
        if F is not None and _check(F, g, x):
            return _tidy(F, x), proof
        F = _special_fallback(g, x, deadline)
        if F is not None:
            return F, proof
    return None, proof


def _special_fallback(g: Expr, x: Expr, deadline: float):
    """The special stage beyond the Risch-Norman ansatz: polylogarithm ladders (Li_n of one pole) and Ei of
    complex arguments (exp(lam x) with complex lam: e^x sin(x)/x); checked by differentiation."""
    for fn in (_polylog_special, _ei_special):
        F = _safe(lambda: _limited_time(lambda: fn(g, x), max(0.1, min(4.0, deadline - time.monotonic()))))
        if F is not None and _check(F, g, x, 3.0):
            return F
    return None


def _polylog_special(g, x):
    r = _polylog_answer(g, x)
    if r is None:
        return None
    F, rest = r
    if rest != ZERO:
        S = _cached(together(rest), x, False, 4.0, True)[0]
        if S is None:
            return None
        F = F + S
    return F


def _ei_special(g, x):
    return _ei_complex_answer(g, x)


def _safe(fn):
    try:
        return fn()
    except (WolfSymbError, ValueError, ZeroDivisionError, _Unsupported, _Undecided, _CosOdd):
        return None


def _limited_time(fn, seconds: float):
    """fn() under a (nested, shortening) kernel time limit; None when it runs out."""
    from .api import time_limit
    from .errors import BudgetExceeded
    if seconds <= 0.05:
        return None
    try:
        with time_limit(seconds):
            return fn()
    except BudgetExceeded:
        return None


def _cached(g: Expr, x: Expr, special: bool, budget: float, light: bool = False):
    """_run with a time budget (kernel calls are interrupted at the deadline), memoised."""
    from .api import time_limit
    from .errors import BudgetExceeded
    from .assumptions import current_assumptions
    key = (g, x, special, current_assumptions().fingerprint)
    hit = _CACHE.get(key)
    if hit is not None and (hit[0] is not None or hit[1] is not None or hit[2] >= budget):
        return hit[0], hit[1]
    if key in _BUSY:
        return None, None
    _BUSY.add(key)
    try:
        with time_limit(budget):
            res = _run(g, x, special, budget, light)
    except (BudgetExceeded, WolfSymbError, ZeroDivisionError, ValueError, RecursionError, _Unsupported, _Undecided):
        res = (None, None)
    finally:
        _BUSY.discard(key)
    if len(_CACHE) > 4000:
        _CACHE.clear()
    _CACHE[key] = (res[0], res[1], budget)
    return res


HOOK_BUDGET = 6.0       # seconds for a subproblem reached through the rules' hook
DECIDE_BUDGET = 30.0    # seconds for the whole integrand


_SPECIAL_HEADS = {"erf", "erfc", "erfi", "expIntegralEi", "expIntegralE", "logIntegral", "sinIntegral",
                  "cosIntegral", "sinhIntegral", "coshIntegral", "fresnelS", "fresnelC", "polyLog", "hpl", "mpl"}


def _hypergeometric_answer(f, x):
    """HG-11 (wolfsymb.hypergeom.recognize.integrate_hypergeometric): x^a (A + B x^b)^c and (a + b x)^p (c + d x)^q
    integrands answered with 2F1 (checked by differentiation); None otherwise."""
    try:
        from .hypergeom.recognize import integrate_hypergeometric
    except ImportError:
        return None
    return integrate_hypergeometric(f, x)


def has_special(F) -> bool:
    """True when F contains a special function (erf, Ei, li, Si, Ci, Li2, ...)."""
    return any(n.kind == "call" and n.name in _SPECIAL_HEADS for n in _nodes(_as(F)))


def integrate_elementary(g, x):
    """An antiderivative of g in x by Risch-Norman, the transcendental Risch algorithm or a special-function
    ansatz (checked by differentiation), or None. Never raises."""
    g, x = _as(g), _as(x)
    return _cached(g, x, SPECIAL.get(), HOOK_BUDGET, True)[0]


def decide(f, x, special: bool | None = None):
    """An antiderivative of f, or None when nothing is found and nothing is decided; raises
    NonElementaryError when the transcendental Risch algorithm proves that no elementary antiderivative
    exists (and, with special=True, no special-function answer was found)."""
    f, x = _as(f), _as(x)
    special = SPECIAL.get() if special is None else special
    F, proof = _cached(f, x, special, DECIDE_BUDGET)
    if F is not None:
        return F
    if special:                         # HG-11 special stage: incomplete Beta / Euler-type answers in 2F1
        H = _hypergeometric_answer(f, x)
        if H is not None:
            return H
    if proof:
        raise NonElementaryError(f"integrate: the integral of {f} is not elementary (proof: {proof})",
                                 data={"proof": proof})
    return None


# The C++ core (cpp/integrate/risch, W10-3) replaces risch_integrate / risch_norman unless WOLFSYMB_PY_REFERENCE=1.
from . import risch_native as _risch_native  # noqa: E402
_risch_native.install(__import__("sys").modules[__name__])


# ---------------------------------------------------------------- numeric certificate of the antiderivative (W10-22)
# The tower writes log(u) = (exp part) + theta + (dropped constant): identities that hold only up to constants 2 pi i n
# that are locally constant on the real line but jump between intervals (or up to a dropped log of a constant). A
# polynomial coefficient of theta turns such a constant into a wrong derivative R' - f on a whole interval, which no
# differentiation of the answer shows. risch_integrate therefore certifies "elementary" answers (both
# implementations, since this wraps the installed function): R' - f is evaluated with Arb (25 digits) at sample points
# of both signs and on several intervals, and an answer that fails is reported "undecided".
_CERT_POINTS = ((-23, 10), (-11, 10), (-7, 10), (-3, 10), (3, 10), (37, 100), (7, 10), (113, 100), (2, 1), (29, 10))
_CERT_PARAMS = (rational(3, 2), rational(7, 5), rational(11, 7), rational(5, 3), rational(13, 9), rational(9, 4))


def _certify_antiderivative(F: Expr, f: Expr, x: Expr) -> bool:
    """True when R' - f vanishes (Arb, 25 digits, relative 1e-10) at every sample point where it can be evaluated, and
    at least three points could be (a point on a pole or outside the domain is skipped)."""
    from .api import evaluate
    try:
        d = diff(F, x) - f
    except Exception:  # noqa: BLE001
        return False
    pars = sorted((v for v in _fs(f) | _fs(F) if v != x), key=str)
    sub = {v: _CERT_PARAMS[i % len(_CERT_PARAMS)] for i, v in enumerate(pars)}
    seen = 0
    for a, b in _CERT_POINTS:
        pt = {**sub, x: rational(a, b)}
        try:
            v = complex(evaluate(substitute(d, pt), backend="arb", digits=25))
            sc = complex(evaluate(substitute(f, pt), backend="arb", digits=25))
        except Exception:  # noqa: BLE001
            continue
        if v != v or sc != sc or abs(v) == float("inf") or abs(sc) == float("inf"):
            continue
        if abs(v) > 1e-10 * max(1.0, abs(sc)):
            return False
        seen += 1
    return seen >= 3


def _install_certificate(mod) -> None:
    raw = mod.risch_integrate

    def risch_integrate(f, x, deadline=None):
        status, val = raw(f, x, deadline)
        if status == "elementary" and not _certify_antiderivative(val, mod._as(f), mod._as(x)):
            return "undecided", "elementary candidate failed the numeric check (branch constants of logarithms)"
        return status, val

    risch_integrate.__doc__ = raw.__doc__
    risch_integrate.reference = getattr(raw, "reference", raw)
    mod.risch_integrate = risch_integrate


_install_certificate(__import__("sys").modules[__name__])

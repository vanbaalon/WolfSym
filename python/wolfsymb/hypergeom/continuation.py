"""Certified analytic continuation for linear ODEs with polynomial coefficients (HG-09; HGE-1 §8.2-8.3).

The numerical kernel is C++ (cpp/holonomic, NumGfun design: Taylor steps by the coefficient recurrence with
rigorous majorant tail bounds, canonical Frobenius bases with logarithms at regular singular points, transition
matrices multiplied along a polygonal path, precision escalation). This module provides

- ``CBall`` / ``BallMatrix``: exact complex balls (dyadic midpoints and radii as Fractions) and matrices of them;
- ``LinearODE``: sum_k p_k(z) D^k with exact coefficients, its theta-form at a point, local exponents;
- ``LocalBasis``: the canonical Frobenius basis at a regular singular point with its declared branch;
- ``ContinuationPath``: exact polygonal paths (segments, circle loops, lassos, "passing above/below" by
  explicit waypoints) and their homotopy class (a reduced word in the free group of loops);
- ``transition_matrix``, ``connection_matrix``, ``monodromy_matrix`` for any system, and the hypergeometric
  front ends ``hyper_system``, ``hyper_connection_matrix``, ``hyper_monodromy``.

Conventions (docs/hypergeom-contract.md §1, HGE-1 §4.3):

- jets are (f, f', ..., f^(r-1)); the transition matrix T(path) maps the jet at the start to the jet at the end
  of the analytic continuation along the path; T(path2 after path1) = T(path2) T(path1);
- the Frobenius basis at a singular point s has local coordinate t = sigma (z - s) (t = sigma / z at infinity)
  and elements y = t^(lambda + n_i) log^k(t)/k! + (higher powers), normalised to 0 at the other initial positions
  (Mezzarobba's canonical basis); t^mu and log t take the principal branch (arg t in (-pi, pi]) at the evaluation
  point where the basis meets the path;
- monodromy acts on the right: continuing the basis (row vector) Y around a loop gives Y M; in jets
  M = Phi^(-1) T(loop) Phi;
- homotopy classes: each finite singular point s gets a ray s + u d (u > 0, d = i unless points are aligned) and a
  generator g_s (crossing the ray counterclockwise around s); the reduced crossing word classifies paths with
  fixed endpoints up to homotopy in the complement of the singular points.
"""

from __future__ import annotations

import cmath
import math
from dataclasses import dataclass, field
from fractions import Fraction

from .. import _core
from .. import api
from ..api import Expr, I, number
from ..errors import (NoCertifiedMethod, NumericalPrecisionError, ParameterPole, UnsupportedDomainError)

__all__ = ["CBall", "BallMatrix", "LinearODE", "LocalBasis", "ContinuationPath", "Infinity", "HyperSpec",
           "ConnectionMatrix", "Monodromy", "transition_matrix", "connection_matrix", "monodromy_matrix",
           "hyper_spec", "hyper_system", "hyper_connection_matrix", "hyper_monodromy", "path_word"]

# ============================================================================================== exact numbers


def _frac(x) -> Fraction:
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, float):
        return Fraction(x)
    if isinstance(x, Expr) and x.kind == "number":
        v = x.to_python()
        return Fraction(v)
    raise TypeError(f"not a rational number: {x!r}")


class QQi(tuple):
    """An exact Gaussian rational (re, im) as a pair of Fractions."""

    def __new__(cls, re, im=0):
        return super().__new__(cls, (_frac(re), _frac(im)))

    re = property(lambda s: s[0])
    im = property(lambda s: s[1])

    def __add__(self, o):
        o = qqi(o)
        return QQi(self[0] + o[0], self[1] + o[1])

    __radd__ = __add__

    def __sub__(self, o):
        o = qqi(o)
        return QQi(self[0] - o[0], self[1] - o[1])

    def __rsub__(self, o):
        return qqi(o) - self

    def __mul__(self, o):
        o = qqi(o)
        return QQi(self[0] * o[0] - self[1] * o[1], self[0] * o[1] + self[1] * o[0])

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = qqi(o)
        d = o[0] * o[0] + o[1] * o[1]
        return QQi((self[0] * o[0] + self[1] * o[1]) / d, (self[1] * o[0] - self[0] * o[1]) / d)

    def __neg__(self):
        return QQi(-self[0], -self[1])

    def abs2(self) -> Fraction:
        return self[0] * self[0] + self[1] * self[1]

    def __abs__(self):
        return math.sqrt(float(self.abs2()))

    def __complex__(self):
        return complex(float(self[0]), float(self[1]))

    def expr(self) -> Expr:
        e = number(self[0])
        if self[1]:
            e = e + number(self[1]) * I
        return e

    def __repr__(self):
        r, i = self
        if not i:
            return str(r)
        if not r:
            return f"{i}*I"
        return f"{r}{'+' if i > 0 else '-'}{abs(i)}*I"


def qqi(z):
    """The exact Gaussian rational of z (int, Fraction, float (exact binary value), complex, Expr number), or None."""
    if isinstance(z, QQi):
        return z
    if isinstance(z, (int, Fraction, float)):
        return QQi(z, 0)
    if isinstance(z, complex):
        return QQi(Fraction(z.real), Fraction(z.imag))
    if isinstance(z, tuple) and len(z) == 2:
        return QQi(z[0], z[1])
    if isinstance(z, Expr):
        if z.kind == "number":
            try:
                return QQi(api.re(z).to_python(), api.im(z).to_python())
            except TypeError:
                return None
        return None
    return None


def _need_qqi(z, what="point"):
    q = qqi(z)
    if q is None:
        raise UnsupportedDomainError(f"the {what} must be an exact (Gaussian) rational number, got {z!r}",
                                     hint="paths and points are exact: use rational(p, q), I, or Python ints/floats")
    return q


def _as_expr(x) -> Expr:
    if isinstance(x, Expr):
        return x
    if isinstance(x, QQi):
        return x.expr()
    if isinstance(x, complex):
        return QQi(x.real, x.imag).expr()
    return api._as_expr(x)


def _is0(e) -> bool:
    e = _as_expr(e)
    if e.kind == "number":
        return e == 0
    try:
        f = api.expand(e)
    except Exception:  # noqa: BLE001
        return False
    return f.kind == "number" and f == 0


def _simp(e) -> Expr:
    e = _as_expr(e)
    if e.kind == "number":
        return e
    try:
        return api.expand(e)
    except Exception:  # noqa: BLE001
        return e


def _int_value(e):
    e = _simp(e)
    if e.kind != "number":
        return None
    q = qqi(e)
    if q is None or q.im != 0 or q.re.denominator != 1:
        return None
    return int(q.re)


def _cnum(e) -> complex:
    """A float approximation of a closed expression (for decisions that are re-checked rigorously)."""
    q = qqi(e) if not isinstance(e, complex) else QQi(e.real, e.imag)
    if q is not None:
        return complex(q)
    b = api.evaluate(_as_expr(e), backend="arb", digits=20)
    return complex(b)


# ============================================================================================== balls


def _part_from_dump(text: str):
    m, e, rm, re = (int(t) for t in text.split())
    mid = Fraction(m) * (Fraction(2) ** e)
    rad = Fraction(rm) * (Fraction(2) ** re)
    return mid, rad


def _is_dyadic(x: Fraction) -> bool:
    return x.denominator & (x.denominator - 1) == 0


def _dyadic_floor(x: Fraction, bits: int = 640) -> Fraction:
    if _is_dyadic(x):
        return x
    return Fraction((x.numerator << bits) // x.denominator, 1 << bits)


def _dyadic_ceil(x: Fraction, bits: int = 640) -> Fraction:
    if _is_dyadic(x):
        return x
    return Fraction(-((-x.numerator << bits) // x.denominator), 1 << bits)


def _dyadic_dump(x: Fraction, rad: Fraction) -> str:
    """Exact dump of a ball containing [x +- rad] (x rounded to a dyadic number, the error added to rad)."""
    mid = _dyadic_floor(x)
    rad = _dyadic_ceil(rad + (x - mid))

    def enc(v: Fraction) -> str:
        if v == 0:
            return "0 0"
        return f"{v.numerator} {-(v.denominator.bit_length() - 1)}"
    return f"{enc(mid)} {enc(rad)}"


def _flog10(x: Fraction) -> float:
    """log10 of a positive Fraction of any size."""
    return math.log10(x.numerator) - math.log10(x.denominator)


def _fsafe(x) -> float:
    """float(x) without OverflowError (beyond the double range: +-inf; display fields only)."""
    try:
        return float(x)
    except OverflowError:
        return math.inf if x > 0 else -math.inf


def rad_text(r: Fraction) -> str:
    """A radius (>= 0) as the exact-radius text of api.Ball: "m e" = m * 2^e, exact for dyadic radii, else rounded
    up to 64 significant bits."""
    r = Fraction(r)
    if r == 0:
        return "0 0"
    d = r.denominator
    if d & (d - 1) == 0:
        return f"{r.numerator} {-(d.bit_length() - 1)}"
    e = r.numerator.bit_length() - d.bit_length() - 64
    m = -((-r.numerator << max(0, -e)) // (d << max(0, e)))      # ceil(r / 2^e)
    return f"{m} {e}"


class CBall:
    """A complex ball [re +- re_rad] + [im +- im_rad] i with exact (Fraction) midpoints and radii.

    Arithmetic (+, -, *, conjugate) is exact on the midpoints and adds rigorous radius bounds, so differences of
    certified values stay certified. ``agrees(ref, digits)`` checks containment of an mpmath reference value to a
    relative tolerance; ``overlaps``/``contains`` are exact comparisons.
    """

    __slots__ = ("re", "im", "re_rad", "im_rad")

    def __init__(self, re, im=Fraction(0), re_rad=Fraction(0), im_rad=Fraction(0)):
        self.re, self.im = _frac(re), _frac(im)
        self.re_rad, self.im_rad = _frac(re_rad), _frac(im_rad)

    @classmethod
    def from_dump(cls, text: str) -> "CBall":
        a, b = text.split("|")
        re, rr = _part_from_dump(a)
        im, ri = _part_from_dump(b)
        return cls(re, im, rr, ri)

    @classmethod
    def exact(cls, z) -> "CBall":
        q = _need_qqi(z, "value")
        return cls(q.re, q.im)

    @property
    def dump(self) -> str:
        return _dyadic_dump(self.re, self.re_rad) + " | " + _dyadic_dump(self.im, self.im_rad)

    # ---- arithmetic
    def _coerce(self, o):
        if isinstance(o, CBall):
            return o
        return CBall.exact(o)

    def __add__(self, o):
        o = self._coerce(o)
        return CBall(self.re + o.re, self.im + o.im, self.re_rad + o.re_rad, self.im_rad + o.im_rad)

    __radd__ = __add__

    def __neg__(self):
        return CBall(-self.re, -self.im, self.re_rad, self.im_rad)

    def __sub__(self, o):
        return self + (-self._coerce(o))

    def __rsub__(self, o):
        return self._coerce(o) - self

    def __mul__(self, o):
        o = self._coerce(o)
        a, b, da, db = self.re, self.im, self.re_rad, self.im_rad
        c, d, dc, dd = o.re, o.im, o.re_rad, o.im_rad
        re = a * c - b * d
        im = a * d + b * c
        rr = abs(a) * dc + abs(c) * da + da * dc + abs(b) * dd + abs(d) * db + db * dd
        ri = abs(a) * dd + abs(d) * da + da * dd + abs(b) * dc + abs(c) * db + db * dc
        return CBall(re, im, rr, ri)

    __rmul__ = __mul__

    def conjugate(self):
        return CBall(self.re, -self.im, self.re_rad, self.im_rad)

    # ---- comparisons
    def overlaps(self, o) -> bool:
        o = self._coerce(o)
        return (abs(self.re - o.re) <= self.re_rad + o.re_rad) and (abs(self.im - o.im) <= self.im_rad + o.im_rad)

    def contains_ball(self, o) -> bool:
        o = self._coerce(o)
        return (abs(self.re - o.re) + o.re_rad <= self.re_rad) and (abs(self.im - o.im) + o.im_rad <= self.im_rad)

    def contains(self, z) -> bool:
        """Exact containment of a number (Gaussian rational / float / complex)."""
        return self.contains_ball(CBall.exact(z))

    def contains_zero(self) -> bool:
        return abs(self.re) <= self.re_rad and abs(self.im) <= self.im_rad

    @property
    def radius(self) -> float:
        """max of the radii as a double upper bound (the smallest subnormal for nonzero radii below the double range,
        inf above it); ``radius_exact`` is the exact Fraction."""
        r = max(self.re_rad, self.im_rad)
        if r == 0:
            return 0.0
        try:
            f = float(r)
        except OverflowError:
            return math.inf
        return f if f > 0 else 5e-324

    @property
    def radius_exact(self) -> Fraction:
        return max(self.re_rad, self.im_rad)

    def abs_upper(self) -> float:
        return math.hypot(float(abs(self.re) + self.re_rad), float(abs(self.im) + self.im_rad))

    def accuracy_digits(self) -> float:
        """log10(|mid| / radius) (inf for exact balls), exact in the exponents: radii and midpoints far outside the
        double range (very high precision, huge or tiny values) give the right number of digits."""
        r = max(self.re_rad, self.im_rad)
        if r == 0:
            return math.inf
        m2 = self.re * self.re + self.im * self.im
        if m2 == 0:
            return -math.inf
        return 0.5 * _flog10(m2) - _flog10(r)

    def to_mpc(self, dps: int = 60):
        import mpmath
        with mpmath.workdps(dps):
            return mpmath.mpc(mpmath.mpf(self.re.numerator) / self.re.denominator,
                              mpmath.mpf(self.im.numerator) / self.im.denominator)

    def agrees(self, ref, digits: int) -> bool:
        """True when the ball is within relative 10^-digits of the reference value (an mpmath number, complex,
        or CBall) including its own radius: |mid - ref| + rad <= 10^-digits |ref|."""
        import mpmath
        dps = digits + 30
        with mpmath.workdps(dps):
            if isinstance(ref, CBall):
                ref = ref.to_mpc(dps)
            r = mpmath.mpc(ref)
            m = self.to_mpc(dps)
            err = (abs(m - r) + mpmath.mpf(self.re_rad.numerator) / self.re_rad.denominator
                   + mpmath.mpf(self.im_rad.numerator) / self.im_rad.denominator)
            return bool(err <= mpmath.mpf(10) ** (-digits) * abs(r))

    def __complex__(self):
        return complex(float(self.re), float(self.im))

    @property
    def mid(self) -> complex:
        return complex(self)

    def ball(self):
        """The value as a wolfsymb Ball (decimal midpoints, float radius)."""
        acc = self.accuracy_digits()
        digits = max(5, min(20000, int(acc) + 2 if math.isfinite(acc) else 50))
        return api.Ball(self._fmt(self.re, digits), self._fmt(self.im, digits), self.radius, _fsafe(self.re),
                        _fsafe(self.im), True, rad_text(self.radius_exact))

    @staticmethod
    def _fmt(x: Fraction, digits: int) -> str:
        import mpmath
        with mpmath.workdps(digits + 5):
            return mpmath.nstr(mpmath.mpf(x.numerator) / x.denominator, digits, min_fixed=-5, max_fixed=5)

    def __str__(self):
        def rtxt(r):
            return api.Ball("0", "0", 0.0, 0.0, 0.0, True, rad_text(r)).radius_text

        def part(m, r):
            if r == 0:
                return self._fmt(m, 30)
            if abs(m) <= r:
                return f"[+/- {rtxt(abs(m) + r)}]"
            d = 4
            if m != 0:
                d = max(4, min(1000, int(_flog10(abs(m)) - _flog10(r)) + 1))
            return f"[{self._fmt(m, d)} +/- {rtxt(r)}]"
        if self.im == 0 and self.im_rad == 0:
            return part(self.re, self.re_rad)
        return f"{part(self.re, self.re_rad)} + {part(self.im, self.im_rad)}*I"

    def __repr__(self):
        return f"CBall({self})"


class BallMatrix:
    """A matrix of complex balls (row-major), with exact composition through Arb (``@``, ``inv``, ``-``)."""

    def __init__(self, rows: int, cols: int, entries: list, info: dict | None = None):
        self.rows, self.cols = rows, cols
        self.entries = list(entries)
        self.info = info or {}

    @classmethod
    def from_core(cls, d: dict) -> "BallMatrix":
        return cls(d["rows"], d["cols"], [CBall.from_dump(s) for s in d["dump"]],
                   {k: d[k] for k in ("prec", "steps", "terms") if k in d})

    @classmethod
    def identity(cls, n: int) -> "BallMatrix":
        return cls(n, n, [CBall(1 if i == j else 0) for i in range(n) for j in range(n)])

    def __getitem__(self, ij):
        i, j = ij
        return self.entries[i * self.cols + j]

    def column(self, j: int) -> list:
        return [self[i, j] for i in range(self.rows)]

    def row(self, i: int) -> list:
        return [self[i, j] for j in range(self.cols)]

    def to_lists(self) -> list:
        return [self.row(i) for i in range(self.rows)]

    def _dumps(self):
        return [e.dump for e in self.entries]

    def _digits(self, o=None):
        d = 30
        for m in (self, o):
            if m is None:
                continue
            for e in m.entries:
                a = e.accuracy_digits()
                if math.isfinite(a):
                    d = max(d, int(a) + 10)
        return min(d, 5000)

    def __matmul__(self, o: "BallMatrix") -> "BallMatrix":
        r = _core.holo_matrix_op("mul", self.rows, self.cols, self._dumps(), o.rows, o.cols, o._dumps(),
                                 self._digits(o))
        return BallMatrix.from_core(r)

    def inv(self) -> "BallMatrix":
        r = _core.holo_matrix_op("inv", self.rows, self.cols, self._dumps(), 0, 0, [], self._digits())
        return BallMatrix.from_core(r)

    def __sub__(self, o: "BallMatrix") -> "BallMatrix":
        return BallMatrix(self.rows, self.cols, [a - b for a, b in zip(self.entries, o.entries)])

    def __add__(self, o: "BallMatrix") -> "BallMatrix":
        return BallMatrix(self.rows, self.cols, [a + b for a, b in zip(self.entries, o.entries)])

    def overlaps(self, o) -> bool:
        if isinstance(o, BallMatrix):
            return all(a.overlaps(b) for a, b in zip(self.entries, o.entries))
        return all(self[i, j].overlaps(o[i][j]) for i in range(self.rows) for j in range(self.cols))

    def contains_identity(self) -> bool:
        return all(self[i, j].contains(1 if i == j else 0) for i in range(self.rows) for j in range(self.cols))

    def max_radius(self) -> float:
        return max(e.radius for e in self.entries)

    def __repr__(self):
        rows = ["  [" + ", ".join(str(e) for e in self.row(i)) + "]" for i in range(self.rows)]
        return "BallMatrix(\n" + ",\n".join(rows) + ")"


# ============================================================================================== operators


def _stirling1_falling(k: int) -> list:
    """Coefficients of the falling factorial x(x-1)...(x-k+1) (signed Stirling numbers of the first kind)."""
    c = [1]
    for j in range(k):
        n = [0] * (len(c) + 1)
        for i, v in enumerate(c):
            n[i + 1] += v
            n[i] -= j * v
        c = n
    return c


def _stirling2(k: int, j: int) -> int:
    if k == j:
        return 1
    if j == 0 or j > k:
        return 0
    return j * _stirling2(k - 1, j) + _stirling2(k - 1, j - 1)


def _padd(p, q):
    n = max(len(p), len(q))
    return [_simp((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)) for i in range(n)]


def _pmul(p, q):
    if not p or not q:
        return []
    out = [number(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if _is0(a):
            continue
        for j, b in enumerate(q):
            out[i + j] = out[i + j] + _as_expr(a) * _as_expr(b)
    return [_simp(c) for c in out]


def _ptrim(p):
    p = [_simp(c) for c in p]
    while p and _is0(p[-1]):
        p.pop()
    return p


def _peval(p, x):
    acc = number(0)
    for c in reversed(p):
        acc = acc * _as_expr(x) + _as_expr(c)
    return _simp(acc)


def _pdivlin(p, root):
    """Synthetic division of p by (x - root): (quotient, remainder)."""
    n = len(p) - 1
    q = [number(0)] * n
    acc = number(0)
    for i in range(n, -1, -1):
        acc = _simp(acc * _as_expr(root) + _as_expr(p[i]))
        if i > 0:
            q[i - 1] = acc
    return q, acc


class LinearODE:
    """The operator sum_{k=0}^r p_k(z) D^k (D = d/dz) with exact polynomial coefficients.

    ``coefficients[k]`` is the list of coefficients of z^0, z^1, ... in p_k (numbers or closed expressions), or
    a polynomial Expr in ``variable``. ``singular`` optionally lists the finite singular points exactly (they are
    otherwise isolated numerically, and identified with exact Gaussian rationals when p_r vanishes there).
    """

    def __init__(self, coefficients, variable: Expr | None = None, singular=None, name: str = ""):
        rows = []
        for c in coefficients:
            if isinstance(c, (list, tuple)):
                rows.append(_ptrim([_as_expr(x) for x in c]))
            else:
                if variable is None:
                    raise UnsupportedDomainError("LinearODE: give the variable for polynomial coefficients")
                e = api.expand(_as_expr(c))
                d = api.degree(e, variable) if not (e.kind == "number") else 0
                rows.append(_ptrim([api.coeff(e, variable, i) if d > 0 else (e if i == 0 else number(0))
                                    for i in range(max(d, 0) + 1)]))
        while rows and not rows[-1]:
            rows.pop()
        if len(rows) < 2:
            raise UnsupportedDomainError("LinearODE: the order must be at least 1")
        self.p = rows
        self.variable = variable
        self.name = name
        self._singular = None if singular is None else [s if s == "infinity" else _as_expr(s) for s in singular]

    @property
    def order(self) -> int:
        return len(self.p) - 1

    def key(self) -> tuple:
        return tuple(tuple(str(c) for c in row) for row in self.p)

    def to_core(self):
        return [[c for c in row] for row in self.p]

    def __repr__(self):
        return f"LinearODE(order {self.order}{', ' + self.name if self.name else ''})"

    @classmethod
    def from_theta(cls, alphas, **kw) -> "LinearODE":
        """From the theta-form sum_k alpha_k(z) theta^k, theta = z D; alphas[k] = coefficient list of alpha_k."""
        r = len(alphas) - 1
        p = [[] for _ in range(r + 1)]
        for k, al in enumerate(alphas):
            for j in range(k + 1):
                s = _stirling2(k, j)
                if s == 0:
                    continue
                term = [number(0)] * j + [_as_expr(c) * s for c in al]   # alpha_k(z) S(k,j) z^j
                p[j] = _padd(p[j], term)
        rows = [_ptrim(row) for row in p]
        # divide by the common power of z (theta-forms carry a factor z)
        v = min(next((i for i, c in enumerate(row) if not _is0(c)), len(row)) for row in rows if row)
        rows = [row[v:] for row in rows]
        return cls(rows, **kw)

    # ---- local structure
    def singular_points(self, digits: int = 30) -> list:
        """Finite singular points: exact when known or identified, else complex floats (with certified disks from
        ``singular_disks``)."""
        if self._singular is not None:
            return [s for s in self._singular if s != "infinity"]
        pts = []
        for dump, rad in self.singular_disks(digits):
            c = CBall.from_dump(dump)
            guess = QQi(Fraction(float(c.re)).limit_denominator(1000), Fraction(float(c.im)).limit_denominator(1000))
            if _is0(_peval(self.p[-1], guess.expr())):
                if all(qqi(q) != guess for q in pts):
                    pts.append(guess.expr())
            else:
                pts.append(complex(c))
        return pts

    def singular_disks(self, digits: int = 30) -> list:
        return _core.holo_singular_disks(self.to_core(), digits)

    def theta_form(self, point, sigma=1) -> list:
        """Q_j coefficient lists of t^m L = sum_j t^j Q_j(theta_t) in the local coordinate t = sigma (z - point)
        (``point="infinity"``: t = sigma / z)."""
        sigma = _as_expr(sigma)
        r = self.order
        if point == "infinity" or point is api.oo:
            degs = [len(row) - 1 for row in self.p]
            m = max(degs[k] - k for k in range(r + 1) if degs[k] >= 0)
            Q = []
            for j in range(0, m + r + 2):
                qj = []
                for k in range(r + 1):
                    i = k + m - j
                    if i < 0 or i >= len(self.p[k]):
                        continue
                    coef = _simp(self.p[k][i] * sigma ** (m - j))
                    if _is0(coef):
                        continue
                    # (-theta)^(falling k) = sum_i s(k,i) (-theta)^i
                    st = _stirling1_falling(k)
                    poly = [number(st[i2] * (-1) ** i2) for i2 in range(len(st))]
                    qj = _padd(qj, [_simp(coef * c) for c in poly])
                Q.append(_ptrim(qj))
        else:
            s = _as_expr(point)
            c = []
            for k in range(r + 1):
                row = self.p[k]
                ck = []
                for i in range(len(row)):
                    acc = number(0)
                    for mm in range(i, len(row)):
                        acc = acc + row[mm] * math.comb(mm, i) * s ** (mm - i)
                    ck.append(_simp(acc))
                c.append(_ptrim(ck))
            val = [next((i for i, x in enumerate(ck) if not _is0(x)), None) for ck in c]
            m = max(k - val[k] for k in range(r + 1) if val[k] is not None)
            Q = []
            for j in range(0, max(len(ck) for ck in c) + m + 1):
                qj = []
                for k in range(r + 1):
                    i = j + k - m
                    if i < 0 or i >= len(c[k]) or _is0(c[k][i]):
                        continue
                    coef = _simp(c[k][i] * sigma ** (m - j))
                    st = _stirling1_falling(k)
                    qj = _padd(qj, [_simp(coef * v) for v in st])
                Q.append(_ptrim(qj))
        while Q and not Q[-1]:
            Q.pop()
        return Q

    def is_regular_singular(self, point, sigma=1) -> bool:
        Q = self.theta_form(point, sigma)
        r = self.order
        return len(Q[0]) - 1 == r and all(len(q) - 1 <= r for q in Q)

    def exponents(self, point, sigma=1, candidates=None) -> list:
        """Local exponents at a regular singular point with multiplicities [(exponent, multiplicity), ...],
        exact (from ``candidates`` checked by exact deflation, or by solving the indicial polynomial)."""
        Q = self.theta_form(point, sigma)
        Q0 = Q[0]
        if len(Q0) - 1 != self.order or any(len(q) - 1 > self.order for q in Q):
            raise NoCertifiedMethod(f"{point} is an irregular singular point (Fuchs' criterion fails)")
        return _roots_exact(Q0, candidates)

    def local_basis(self, point, sigma=1, candidates=None) -> "LocalBasis":
        ex = self.exponents(point, sigma, candidates)
        return LocalBasis(self, point, _as_expr(sigma), _group_exponents(ex), self.theta_form(point, sigma))


def _roots_exact(poly, candidates=None) -> list:
    p = list(poly)
    out = []
    for c in candidates or []:
        c = _simp(c)
        if any(_is0(c - e) for e, _ in out):
            continue
        mult = 0
        while len(p) > 1:
            q, rem = _pdivlin(p, c)
            if not _is0(rem):
                break
            p = q
            mult += 1
        if mult:
            out.append((c, mult))
    p = _ptrim(p)
    while len(p) > 1:
        deg = len(p) - 1
        if deg == 1:
            root = _simp(-p[0] / p[1])
        elif deg == 2:
            a, b, c = p[2], p[1], p[0]
            disc = _simp(b * b - 4 * a * c)
            root = _simp((-b + api.sqrt(disc)) / (2 * a))
        else:
            raise NoCertifiedMethod("indicial polynomial of degree > 2 without known roots",
                                    hint="pass the local exponents as candidates")
        mult = 0
        while len(p) > 1:
            q, rem = _pdivlin(p, root)
            if not _is0(rem):
                break
            p, mult = q, mult + 1
        if mult == 0:
            raise NoCertifiedMethod("could not certify the roots of the indicial polynomial")
        out.append((root, mult))
        p = _ptrim(p)
    return out


def _group_exponents(ex) -> list:
    """Group (exponent, multiplicity) pairs whose differences are integers: [(leader, offsets, mults)]."""
    groups = []
    for e, mu in ex:
        for g in groups:
            d = _int_value(e - g[0][0])
            if d is not None:
                g.append((e, mu, d))
                break
        else:
            groups.append([(e, mu, 0)])
    out = []
    for g in groups:
        dmin = min(d for _, _, d in g)
        lead = next(e for e, _, d in g if d == dmin)
        items = sorted(((d - dmin, mu) for _, mu, d in g))
        out.append((lead, [o for o, _ in items], [m for _, m in items]))
    # deterministic order: by the real part of the leader, then text
    out.sort(key=lambda g: (_cnum(g[0]).real, str(g[0])))
    return out


@dataclass
class LocalBasis:
    """The canonical Frobenius basis of ``system`` at a regular singular point.

    Elements, in order: for each group (leader lambda, offsets n_i, multiplicities m_i) and each k < m_i,
    y = t^(lambda + n_i) log^k(t)/k! + ..., with coefficient 0 at the other initial positions. Local coordinate
    t = sigma (z - point), or t = sigma / z at infinity; branch: principal t^mu and log t (arg t in (-pi, pi]) at
    the point where the basis meets a path.
    """

    system: LinearODE
    point: object
    sigma: Expr
    groups: list
    Q: list

    @property
    def at_infinity(self) -> bool:
        return self.point == "infinity" or self.point is api.oo

    @property
    def elements(self) -> list:
        out = []
        for lead, offs, mults in self.groups:
            for o, m in zip(offs, mults):
                for k in range(m):
                    out.append((_simp(lead + o), k))
        return out

    def index(self, exponent, k: int = 0) -> int:
        for i, (e, kk) in enumerate(self.elements):
            if kk == k and _is0(e - exponent):
                return i
        raise UnsupportedDomainError(f"no basis element t^({exponent}) log^{k}")

    def to_core(self) -> dict:
        return dict(Q=[[c for c in q] for q in self.Q],
                    groups=[(lead, list(offs), list(mults)) for lead, offs, mults in self.groups],
                    infinity=self.at_infinity, point=0 if self.at_infinity else _as_expr(self.point),
                    sigma=self.sigma)

    def key(self) -> tuple:
        return (self.system.key(), str(self.point), str(self.sigma))

    def radius(self) -> float:
        """Radius (in t) of the disk where the local series are certified by the kernel's majorant."""
        return _core.holo_frobenius_radius(self.to_core())

    def coordinate(self) -> str:
        if self.at_infinity:
            return f"t = {self.sigma}/z"
        s = self.point
        return f"t = {self.sigma}*(z - {s})" if str(self.sigma) != "1" else f"t = z - {s}"

    def coefficients(self, nterms: int = 8, digits: int = 30) -> list:
        """u[e][n][l]: y_e = t^lambda sum_n sum_l u t^n log^l(t)/l! (balls)."""
        raw = _core.holo_frobenius_coefficients(self.to_core(), nterms, digits)
        return [[[CBall.from_dump(c) for c in row] for row in el] for el in raw]

    def coefficients_exact(self, nterms: int = 8):
        """Exact rational log-coefficients, with every recurrence residual checked.

        Same indexing and canonical normalization as coefficients(). Currently
        requires rational theta coefficients and rational indicial exponents.
        """
        from .exact_frobenius import coefficients
        return coefficients(self,nterms)

    def series_exact(self, nterms: int = 8):
        """Finite exact Frobenius expressions, not global solutions or enclosures."""
        from .exact_frobenius import expressions
        return expressions(self,nterms)

    def eval_point(self, toward, fraction: float = 0.5):
        """An exact point at distance about fraction * radius from the singular point, in the direction of
        ``toward`` (a point, or a direction for infinity), never beyond ``toward`` itself."""
        R = self.radius()
        if not math.isfinite(R) or R > 1e6:
            R = 2.0
        if self.at_infinity:
            d = _need_qqi(toward, "direction")
            if d.abs2() == 0:
                raise UnsupportedDomainError("direction 0")
            # |t| = fraction * R  <=>  |z| = 1/(fraction R)
            rad = Fraction(1 / (fraction * R)).limit_denominator(64)
            rad = max(rad, Fraction(1, 64))
            # scale the direction to modulus >= rad (rational): z = d * ceil-ish factor
            f = Fraction(float(rad) / abs(d)).limit_denominator(64)
            while abs(d * f) < float(rad):
                f += Fraction(1, 64)
            return d * f
        s = _need_qqi(self.point)
        w = _need_qqi(toward)
        dist = abs(w - s)
        if dist == 0:
            raise UnsupportedDomainError("the path must leave the singular point")
        target = fraction * R / abs(complex(_cnum(self.sigma)))
        if dist <= target:
            return w
        f = Fraction(target / dist).limit_denominator(1 << 12)
        while abs((w - s) * f) > target:
            f -= Fraction(1, 1 << 12)
        return s + (w - s) * f

    def describe(self) -> str:
        els = ", ".join(f"t^({e})" + (f" log^{k}(t)/{math.factorial(k)}" if k else "") for e, k in self.elements)
        where = "infinity" if self.at_infinity else str(self.point)
        return (f"Frobenius basis at {where}: {els}; {self.coordinate()}; principal t^mu and log t "
                "(arg t in (-pi, pi]) where the basis meets the path")

    def __repr__(self):
        return f"LocalBasis({self.describe()})"


# ============================================================================================== paths


class Infinity:
    """The point at infinity reached along a direction (a path endpoint for connections to infinity)."""

    def __init__(self, direction=1):
        self.direction = _need_qqi(direction, "direction")

    def __eq__(self, o):
        return isinstance(o, Infinity) and o.direction == self.direction

    def __hash__(self):
        return hash(("inf", self.direction))

    def __repr__(self):
        return f"Infinity(direction={self.direction})"


def _approx_qqi(z: complex, den: int = 1 << 16) -> QQi:
    return QQi(Fraction(z.real).limit_denominator(den), Fraction(z.imag).limit_denominator(den))


class ContinuationPath:
    """An exact polygonal continuation path z_0 -> z_1 -> ... (Gaussian rational waypoints).

    ``ContinuationPath(start, waypoints=(...), end=...)`` or ``ContinuationPath([z0, z1, ...])``. Constructors:
    ``segment``, ``circle`` (a polygon around a centre, starting and ending at a given point), ``loop`` (a lasso
    around a singular point or infinity from a base point), ``to`` (with ``passing="above"/"below"`` a point,
    defined by the explicit waypoint s +- i*height). Paths compose with ``+`` (or ``then``); the homotopy class
    relative to a set of singular points is ``word(singular_points)``.
    """

    def __init__(self, start, waypoints=(), end=None):
        if isinstance(start, list) or (isinstance(start, tuple) and not isinstance(start, QQi)):
            pts = list(start)
        else:
            pts = [start, *waypoints] + ([end] if end is not None else [])
        conv = []
        for p in pts:
            if isinstance(p, Infinity):
                conv.append(p)
            else:
                conv.append(_need_qqi(p))
        out = []
        for p in conv:
            if not out or out[-1] != p:
                out.append(p)
        if not out:
            raise UnsupportedDomainError("empty path")
        self.points = out

    @property
    def start(self):
        return self.points[0]

    @property
    def end(self):
        return self.points[-1]

    @property
    def is_closed(self) -> bool:
        return len(self.points) > 1 and self.points[0] == self.points[-1]

    def __add__(self, other: "ContinuationPath") -> "ContinuationPath":
        if other.start != self.end:
            raise UnsupportedDomainError(f"paths do not connect: {self.end} != {other.start}")
        return ContinuationPath(self.points + other.points[1:])

    then = __add__

    def reversed(self) -> "ContinuationPath":
        return ContinuationPath(list(reversed(self.points)))

    def __eq__(self, o):
        return isinstance(o, ContinuationPath) and self.points == o.points

    def __hash__(self):
        return hash(tuple(self.points))

    def key(self) -> tuple:
        return tuple(self.points)

    def __repr__(self):
        return "ContinuationPath(" + " -> ".join(str(p) for p in self.points) + ")"

    def exprs(self) -> list:
        return [p.expr() for p in self.points]

    # ---- constructors
    @classmethod
    def segment(cls, a, b) -> "ContinuationPath":
        return cls([a, b])

    @classmethod
    def circle(cls, centre=None, through=None, radius=None, orientation: str = "ccw", turns: int = 1,
               vertices: int = 16, center=None) -> "ContinuationPath":
        """A closed polygon with ``vertices`` vertices on the circle around ``centre`` through ``through`` (or of
        ``radius``, starting at centre + radius), traversed ``turns`` times counterclockwise ("ccw") or clockwise.
        The polygon is homotopic to the circle in the complement of any point not between the two (the
        vertices are rational approximations; the inner radius is at least cos(pi/vertices) of the radius)."""
        centre = centre if centre is not None else center
        c = _need_qqi(centre if centre is not None else 0, "centre")
        if through is not None:
            p0 = _need_qqi(through)
        else:
            if radius is None:
                raise UnsupportedDomainError("circle: give through= or radius=")
            p0 = c + _need_qqi(radius)
        v = p0 - c
        rr = abs(v)
        if rr == 0:
            raise UnsupportedDomainError("circle: zero radius")
        th0 = math.atan2(float(v.im), float(v.re))
        sgn = 1 if orientation in ("ccw", "counterclockwise", "positive", +1) else -1
        pts = [p0]
        n = max(4, int(vertices))
        for t in range(turns):
            for k in range(1, n + 1):
                if k == n:
                    pts.append(p0)
                    continue
                th = th0 + sgn * 2 * math.pi * k / n
                pts.append(c + _approx_qqi(complex(rr * math.cos(th), rr * math.sin(th))))
        return cls(pts)

    @classmethod
    def loop(cls, around, basepoint, radius=None, orientation: str = "ccw", vertices: int = 16,
             direction=None) -> "ContinuationPath":
        """A lasso based at ``basepoint``: straight to the circle of ``radius`` around ``around``, once around it,
        and back. ``around="infinity"``: out along ``direction`` (default i) to a circle centred at 0 enclosing
        every point within |z| < radius, traversed clockwise for orientation "ccw" (positive around infinity)."""
        b = _need_qqi(basepoint)
        if around in ("infinity", "oo") or around is api.oo:
            d = _need_qqi(direction if direction is not None else I)
            R = float(_frac(radius)) if radius is not None else 2 * abs(b) + 2
            # a point on the ray b + u d with |.| >= R
            u = Fraction(1)
            while abs(b + d * u) < R:
                u *= 2
            p = b + d * u
            circ = cls.circle(centre=0, through=p, orientation="cw" if orientation == "ccw" else "ccw",
                              vertices=max(vertices, 16))
            return cls([b, p]) + circ + cls([p, b])
        s = _need_qqi(around, "centre")
        dist = abs(b - s)
        if dist == 0:
            raise UnsupportedDomainError("the base point is the singular point")
        if radius is not None:
            radius = float(_frac(radius)) if not isinstance(radius, float) else radius
        if radius is None or radius >= dist:
            return cls.circle(centre=s, through=b, orientation=orientation, vertices=vertices)
        f = Fraction(float(radius) / dist).limit_denominator(1 << 12)
        p = s + (b - s) * f
        circ = cls.circle(centre=s, through=p, orientation=orientation, vertices=vertices)
        return cls([b, p]) + circ + cls([p, b])

    @classmethod
    def to(cls, end, start=0, passing=None, height=Fraction(1, 2)) -> "ContinuationPath":
        """From ``start`` to ``end``; ``passing=("above", s)`` (or "above_1", "below_1", ("below", s)) inserts the
        waypoint s + i*height (above) or s - i*height (below): the path is start -> s +- i h -> end. For real
        start < s < end this passes the point s on that side, which fixes the sheet (HGE-1 §12.4)."""
        pts = [start]
        if passing is not None:
            if isinstance(passing, str):
                side, _, sval = passing.partition("_")
                sval = Fraction(sval) if sval else Fraction(1)
            else:
                side, sval = passing
            s = _need_qqi(sval)
            h = _frac(height)
            if side == "above":
                pts.append(s + QQi(0, h))
            elif side == "below":
                pts.append(s - QQi(0, h))
            else:
                raise UnsupportedDomainError("passing must be 'above' or 'below'")
        pts.append(end)
        return cls(pts)

    def word(self, singular_points, root=None, direction=None) -> tuple:
        return path_word(self.points, singular_points, root=root, direction=direction)


def _ray_direction(sing: list) -> QQi:
    for d in (QQi(0, 1), QQi(1, 7), QQi(-1, 7), QQi(2, 9), QQi(1, 3), QQi(-2, 5)):
        ok = True
        for i, a in enumerate(sing):
            for b in sing[:i]:
                w = a - b
                if d.re * w.im - d.im * w.re == 0:
                    ok = False
        if ok:
            return d
    raise UnsupportedDomainError("cannot choose disjoint rays for the singular points")


def path_word(points, singular_points, root=None, direction=None) -> tuple:
    """The reduced word of a polygonal path in the free group on loops around the singular points.

    Each finite singular point s (exact) gets the ray s + u d (u > 0; d = i unless two points are aligned
    vertically); crossing it counterclockwise around s contributes (index, +1), clockwise (index, -1). A path
    starting exactly at ``root`` (a singular point where the germ is analytic) ignores that start, and leading
    letters of the root are dropped (loops around the root do not change the germ). Paths through a singular
    point raise UnsupportedDomainError.
    """
    sing = [_need_qqi(s, "singular point") for s in singular_points if not (s == "infinity" or s is api.oo)]
    pts = [p for p in points if not isinstance(p, Infinity)]
    d = _need_qqi(direction) if direction is not None else _ray_direction(sing)
    root_q = _need_qqi(root) if root is not None else None
    letters = []
    for a, b in zip(pts, pts[1:]):
        cross = []
        for idx, s in enumerate(sing):
            if a == s and root_q is not None and s == root_q and a == pts[0]:
                continue
            if a == s or b == s:
                raise UnsupportedDomainError(f"the path passes through the singular point {s}")
            def side(z):
                w = z - s
                return d.re * w.im - d.im * w.re
            sa, sb = side(a), side(b)
            la, lb = sa > 0, sb > 0
            if la == lb:
                # collinear segment through s?
                if sa == 0 and sb == 0:
                    wa, wb = a - s, b - s
                    ua, ub = d.re * wa.re + d.im * wa.im, d.re * wb.re + d.im * wb.im
                    if (ua < 0 < ub) or (ub < 0 < ua):
                        raise UnsupportedDomainError(f"the path passes through the singular point {s}")
                continue
            t = sa / (sa - sb)
            x = a + (b - a) * t
            w = x - s
            u = d.re * w.re + d.im * w.im
            if u == 0:
                raise UnsupportedDomainError(f"the path passes through the singular point {s}")
            if u < 0:
                continue
            cross.append((t, idx, +1 if (not la and lb) else -1))
        cross.sort()
        for _, idx, e in cross:
            if letters and letters[-1] == (idx, -e):
                letters.pop()
            else:
                letters.append((idx, e))
    if root_q is not None and root_q in sing:
        r = sing.index(root_q)
        while letters and letters[0][0] == r:
            letters.pop(0)
    return tuple(letters)


# ============================================================================================== transport

_CACHE: dict = {}
_CACHE_MAX = 256


def _connect(ode: LinearODE, pts: list, src: LocalBasis | None, dst: LocalBasis | None, right, digits: int,
             safety: float = 0.5) -> BallMatrix:
    key = (ode.key(), tuple(pts), src.key() if src else None, dst.key() if dst else None,
           None if right is None else tuple(tuple(str(x) for x in row) for row in right), digits, safety)
    hit = _CACHE.get(key)
    if hit is not None:
        return hit
    res = _core.holo_connect(ode.to_core(), [p.expr() for p in pts], src.to_core() if src else None,
                             dst.to_core() if dst else None, right, digits, 1 << 17, safety)
    M = BallMatrix.from_core(res)
    if len(_CACHE) >= _CACHE_MAX:
        _CACHE.pop(next(iter(_CACHE)))
    _CACHE[key] = M
    return M


def _resolve_endpoints(path: ContinuationPath, src: LocalBasis | None, dst: LocalBasis | None) -> list:
    """Replace a start at src's singular point (or infinity) and an end at dst's by evaluation points."""
    pts = list(path.points)
    if src is not None:
        if src.at_infinity:
            if not isinstance(pts[0], Infinity):
                raise UnsupportedDomainError("a path from infinity starts with Infinity(direction)")
            nxt = pts[1] if len(pts) > 1 else None
            e = src.eval_point(pts[0].direction)
            pts = [e] + pts[1:]
        else:
            s = _need_qqi(src.point)
            if pts[0] == s:
                if len(pts) < 2:
                    raise UnsupportedDomainError("a path from a singular point needs a second point")
                toward = pts[1]
                if isinstance(toward, Infinity):
                    toward = s + toward.direction * 1000
                e = src.eval_point(toward)
                pts = [e] + (pts[1:] if pts[1] != e else pts[2:])
    if dst is not None:
        if dst.at_infinity:
            if not isinstance(pts[-1], Infinity):
                raise UnsupportedDomainError("a path to infinity ends with Infinity(direction)")
            e = dst.eval_point(pts[-1].direction)
            prev = pts[-2] if len(pts) > 1 else None
            pts = pts[:-1] + ([e] if prev != e else [])
        else:
            s = _need_qqi(dst.point)
            if pts[-1] == s:
                if len(pts) < 2:
                    raise UnsupportedDomainError("a path to a singular point needs a previous point")
                prev = pts[-2]
                if isinstance(prev, Infinity):
                    e = dst.eval_point(s + prev.direction * 1000)
                    pts = [prev, e]
                else:
                    e = dst.eval_point(prev)
                    pts = pts[:-1] if prev == e else pts[:-1] + [e]
    if any(isinstance(p, Infinity) for p in pts):
        raise UnsupportedDomainError("Infinity is allowed only as an endpoint of a connection to infinity")
    return pts


def transition_matrix(system: LinearODE, path, digits: int = 30) -> BallMatrix:
    """The certified transition matrix of the jets (f, ..., f^(r-1)) along a path of ordinary points."""
    path = path if isinstance(path, ContinuationPath) else ContinuationPath(path)
    return _connect(system, path.points, None, None, None, digits)


def connection_matrix(system: LinearODE, path, src: LocalBasis | None = None, dst: LocalBasis | None = None,
                      digits: int = 30) -> BallMatrix:
    """Phi_dst^(-1) T(path) Phi_src: from the local basis ``src`` (or the jets at the start) to the local basis
    ``dst`` (or the jets at the end). A path may start/end exactly at the singular points of the bases (or at
    ``Infinity(direction)``): the evaluation points are then chosen on its first/last segment."""
    path = path if isinstance(path, ContinuationPath) else ContinuationPath(path)
    pts = _resolve_endpoints(path, src, dst)
    return _connect(system, pts, src, dst, None, digits)


def monodromy_matrix(system: LinearODE, loop, basis: LocalBasis | None = None, digits: int = 30) -> BallMatrix:
    """The monodromy of a closed path: T(loop) in jets at the base point, or Phi^(-1) T Phi in a local basis
    (the base point joined to the basis' evaluation point by a straight segment and back)."""
    loop = loop if isinstance(loop, ContinuationPath) else ContinuationPath(loop)
    if not loop.is_closed:
        raise UnsupportedDomainError("a monodromy path must be closed")
    if basis is None:
        return transition_matrix(system, loop, digits)
    b = loop.start
    if basis.at_infinity:
        e = basis.eval_point(b)
    else:
        e = basis.eval_point(b)
    pts = ([e] if e != b else []) + loop.points + ([e] if e != b else [])
    return _connect(system, pts, basis, basis, None, digits)


# ============================================================================================== hypergeometric systems

_HEADS = {
    "hypergeometric0F1": (0, 1, False), "hypergeometric0F1Regularized": (0, 1, True),
    "hypergeometric1F1": (1, 1, False), "hypergeometric1F1Regularized": (1, 1, True),
    "hypergeometric2F1": (2, 1, False), "hypergeometric2F1Regularized": (2, 1, True),
}


@dataclass(frozen=True)
class HyperSpec:
    """A hypergeometric function without its argument: kind "pfq" (upper a, lower b, regularized) or "u"
    (Tricomi U(a, b, .)); z is the argument when one was given."""

    kind: str
    a: tuple
    b: tuple
    regularized: bool = False
    z: object = None

    def key(self) -> tuple:
        return (self.kind, tuple(str(x) for x in self.a), tuple(str(x) for x in self.b), self.regularized)

    @property
    def p(self) -> int:
        return len(self.a)

    @property
    def q(self) -> int:
        return len(self.b)

    def name(self) -> str:
        if self.kind == "u":
            return f"U({self.a[0]}, {self.b[0]}, z)"
        reg = "~" if self.regularized else ""
        return f"{self.p}F{self.q}{reg}({', '.join(map(str, self.a))}; {', '.join(map(str, self.b))}; z)"

    def head(self, z):
        """The head expression at argument z."""
        z = _as_expr(z)
        if self.kind == "u":
            return api.hypergeometricU(self.a[0], self.b[0], z)
        fn = api.hypergeometricPFQRegularized if self.regularized else api.hypergeometricPFQ
        return fn(list(self.a), list(self.b), z)


def hyper_spec(F, z=None) -> HyperSpec:
    """Parse a hypergeometric head (hypergeometric0F1/1F1/2F1/PFQ[Regularized], hypergeometricU), a HyperSpec, or
    a tuple (a_list, b_list[, z])."""
    if isinstance(F, HyperSpec):
        return F
    if isinstance(F, tuple) and len(F) in (2, 3):
        return HyperSpec("pfq", tuple(_as_expr(x) for x in F[0]), tuple(_as_expr(x) for x in F[1]), False,
                         _as_expr(F[2]) if len(F) == 3 else z)
    if isinstance(F, Expr) and F.kind == "call":
        name, args = F.name, list(F.args)
        if name in _HEADS:
            p, q, reg = _HEADS[name]
            return HyperSpec("pfq", tuple(args[:p]), tuple(args[p:p + q]), reg, args[-1])
        if name in ("hypergeometricPFQ", "hypergeometricPFQRegularized"):
            p, q = _int_value(args[0]), _int_value(args[1])
            return HyperSpec("pfq", tuple(args[2:2 + p]), tuple(args[2 + p:2 + p + q]),
                             name.endswith("Regularized"), args[-1])
        if name == "hypergeometricU":
            return HyperSpec("u", (args[0],), (args[1],), False, args[2])
    raise UnsupportedDomainError(f"not a hypergeometric function: {F!r}",
                                 hint="pass hypergeometric2F1(a, b, c, z) (or another head), or (a_list, b_list)")


class HypergeometricSystem(LinearODE):
    """The ODE of a hypergeometric function with its exact singular points and local exponents."""

    def __init__(self, spec: HyperSpec):
        self.spec = spec
        a, b = list(spec.a), list(spec.b)
        if spec.kind == "u":
            a, b_list = [spec.a[0]], [spec.b[0]]
            b = b_list
        # theta-form: theta prod (theta + b_j - 1) - z prod (theta + a_i)
        P = [number(0), number(1)]
        for bj in b:
            P = _pmul(P, [_simp(bj - 1), number(1)])
        Qp = [number(1)]
        for ai in a:
            Qp = _pmul(Qp, [_as_expr(ai), number(1)])
        r = max(len(P), len(Qp)) - 1
        alphas = []
        for k in range(r + 1):
            pk = P[k] if k < len(P) else number(0)
            qk = Qp[k] if k < len(Qp) else number(0)
            alphas.append([pk, _simp(-qk)])
        p, q = len(a), len(b)
        if spec.kind == "pfq" and p > q + 1:
            raise NoCertifiedMethod(f"{p}F{q} with p > q + 1 diverges: no value without a summation prescription")
        sing = [number(0)] + ([number(1)] if (spec.kind == "pfq" and p == q + 1) else [])
        name = spec.name()
        tmp = LinearODE.from_theta(alphas)
        super().__init__(tmp.p, singular=sing, name=name)
        self.regular_infinity = spec.kind == "pfq" and p == q + 1

    def exponent_candidates(self, point) -> list:
        a, b = list(self.spec.a), list(self.spec.b)
        if point == "infinity" or point is api.oo:
            return list(a)
        if _is0(_as_expr(point)):
            return [number(0)] + [_simp(1 - bj) for bj in b]
        if _is0(_as_expr(point) - 1):
            s = _simp(sum(b, number(0)) - sum(a, number(0)))
            return [number(k) for k in range(len(b))] + [s]
        return [number(k) for k in range(self.order)]

    def default_sigma(self, point):
        if point == "infinity" or point is api.oo:
            return number(-1)       # t = -1/z: t^a = (-z)^(-a), principal on |arg(-z)| < pi (DLMF 15.8.2)
        if _is0(_as_expr(point) - 1):
            return number(-1)       # t = 1 - z (DLMF 15.10.21 basis)
        return number(1)

    def local_basis(self, point, sigma=None, candidates=None) -> LocalBasis:
        if point is api.oo or point == "oo":
            point = "infinity"
        if point == "infinity" and not self.regular_infinity:
            raise NoCertifiedMethod("infinity is an irregular singular point of this equation: use hyper_asymptotic")
        sigma = self.default_sigma(point) if sigma is None else sigma
        return super().local_basis(point, sigma, candidates or self.exponent_candidates(point))

    def analytic_index(self, basis0: LocalBasis) -> int:
        """Index of the element of the basis at 0 that is the hypergeometric series (exponent 0, no log)."""
        return basis0.index(number(0), 0)


_SYSTEMS: dict = {}


def hyper_system(F) -> HypergeometricSystem:
    """The hypergeometric ODE of F (a head or HyperSpec), with exact singular points and local exponents."""
    spec = hyper_spec(F)
    k = spec.key()
    sys_ = _SYSTEMS.get(k)
    if sys_ is None:
        for x in (*spec.a, *spec.b):
            if _core.free_symbols(_as_expr(x)):
                raise UnsupportedDomainError("continuation needs numeric parameters",
                                             hint="substitute values for the parameters first")
        sys_ = HypergeometricSystem(spec)
        _SYSTEMS[k] = sys_
    return sys_


def _point_of(p):
    if p in ("infinity", "oo") or p is api.oo:
        return "infinity"
    return _need_qqi(p)


@dataclass
class ConnectionMatrix:
    """A certified connection matrix: columns express the source basis in the target basis
    (source element j = sum_i C[i, j] target element i), along ``path``."""

    matrix: BallMatrix
    basis_from: object
    basis_to: object
    path: ContinuationPath
    digits: int

    def explain(self) -> str:
        src = self.basis_from.describe() if isinstance(self.basis_from, LocalBasis) else str(self.basis_from)
        dst = self.basis_to.describe() if isinstance(self.basis_to, LocalBasis) else str(self.basis_to)
        return (f"from: {src}\nto: {dst}\npath: {self.path}\nTaylor steps: {self.matrix.info.get('steps')}, "
                f"working precision {self.matrix.info.get('prec')} bits, {self.digits} digits requested")

    def __getitem__(self, ij):
        return self.matrix[ij]

    def __repr__(self):
        return f"ConnectionMatrix({self.matrix!r})"


def _default_connection_path(sys_, p_from, p_to) -> ContinuationPath:
    def pt(p, toward):
        if p == "infinity":
            return Infinity(toward)
        return p
    if p_from != "infinity" and p_to != "infinity":
        return ContinuationPath([p_from, p_to])
    if p_from == "infinity" and p_to == "infinity":
        raise UnsupportedDomainError("give a path from infinity to infinity")
    # through the negative real axis (|arg(-z)| < pi is where the principal basis at infinity is analytic)
    fin = p_to if p_from == "infinity" else p_from
    if fin == QQi(0):
        mid = [QQi(0)]
    else:
        mid = [fin, QQi(fin.re, fin.im + Fraction(1, 2)) if fin.im == 0 else fin, QQi(-1, Fraction(1, 2))] \
            if fin.re > 0 else [fin]
    if p_from == "infinity":
        return ContinuationPath([Infinity(-1)] + list(reversed(mid)))
    return ContinuationPath(mid + [Infinity(-1)])


def hyper_connection_matrix(F, from_=0, to=1, path=None, digits: int = 30, **kw) -> ConnectionMatrix:
    """The connection matrix of the hypergeometric ODE of F between local bases.

    ``from_``/``to``: a singular point (0, 1, "infinity") — its canonical Frobenius basis (``hyper_system(F)
    .local_basis(point)``) — or an ordinary point (the jet basis there). Default paths: the segment between finite
    points; to/from infinity along the negative real axis (where (-z)^(-a) is principal). Columns: source
    elements in the target basis.
    """
    if "from" in kw:
        from_ = kw.pop("from")
    sys_ = hyper_system(F)
    pf, pt = _point_of(from_), _point_of(to)
    sing = [_need_qqi(s) for s in sys_.singular_points()]
    src = sys_.local_basis(pf) if (pf == "infinity" or pf in sing) else None
    dst = sys_.local_basis(pt) if (pt == "infinity" or pt in sing) else None
    if path is None:
        path = _default_connection_path(sys_, pf, pt)
    elif not isinstance(path, ContinuationPath):
        path = ContinuationPath(path)
    M = connection_matrix(sys_, path, src, dst, digits)
    return ConnectionMatrix(M, src if src else f"jets at {pf}", dst if dst else f"jets at {pt}", path, digits)


@dataclass
class Monodromy:
    """A certified monodromy matrix (right action on the basis: continued basis = basis * matrix)."""

    matrix: BallMatrix
    basis: object
    loop: ContinuationPath
    around: object
    digits: int
    word: tuple = ()

    def explain(self) -> str:
        b = self.basis.describe() if isinstance(self.basis, LocalBasis) else str(self.basis)
        return (f"loop {self.loop} around {self.around} (word {self.word}); basis: {b}; "
                f"working precision {self.matrix.info.get('prec')} bits")

    def __repr__(self):
        return f"Monodromy(around={self.around}, {self.matrix!r})"


def hyper_monodromy(F, around=1, basepoint=None, basis: str = "jets", loop=None, digits: int = 30,
                    orientation: str = "ccw") -> Monodromy:
    """The monodromy of the hypergeometric ODE of F around a singular point (0, 1 or "infinity").

    ``basepoint`` (exact; default 1/2 for 0 and 1, 2i for infinity); ``loop`` overrides the lasso
    ``ContinuationPath.loop(around, basepoint)``. ``basis="jets"``: the transition matrix of the jets at the base
    point; ``basis="local"``: in the Frobenius basis at ``around`` (diagonal e^(2 pi i lambda) blocks times the
    unipotent log part).
    """
    sys_ = hyper_system(F)
    pa = _point_of(around)
    if basepoint is None:
        basepoint = QQi(0, 2) if pa == "infinity" else QQi(Fraction(1, 2))
    b = _need_qqi(basepoint)
    if loop is None:
        if pa == "infinity":
            loop = ContinuationPath.loop("infinity", b, orientation=orientation)
        else:
            sing = [_need_qqi(s) for s in sys_.singular_points()]
            others = [abs(s - pa) for s in sing if s != pa]
            rad = None
            if others and abs(b - pa) >= min(others):
                rad = min(others) / 2
            loop = ContinuationPath.loop(pa, b, radius=rad, orientation=orientation)
    elif not isinstance(loop, ContinuationPath):
        loop = ContinuationPath(loop)
    if basis == "jets":
        M = monodromy_matrix(sys_, loop, None, digits)
        bas = f"jets at {b}"
    elif basis in ("local", "frobenius"):
        bas = sys_.local_basis(pa)
        M = monodromy_matrix(sys_, loop, bas, digits)
    else:
        raise UnsupportedDomainError("basis must be 'jets' or 'local'")
    w = loop.word(sys_.singular_points())
    return Monodromy(M, bas, loop, around, digits, w)


def arb_jet(F, z, order: int = 1, digits: int = 30) -> list:
    """The principal jet (F, F', ...) at an exact point by Arb's acb_hypgeom functions (an independent oracle for
    the transport; 2F1 gets Arb's exact integer-difference flags, decided exactly here)."""
    spec = hyper_spec(F)
    ze = _need_qqi(z).expr()
    flags = 0
    if spec.kind == "u":
        kind, params, p = "u", [spec.a[0], spec.b[0]], 0
    elif spec.p == 2 and spec.q == 1:
        kind, params, p = "2f1", [*spec.a, spec.b[0]], 0
        a, b = spec.a
        c = spec.b[0]
        for bit, d in ((2, a - b), (4, a - c), (8, b - c), (16, a + b - c)):
            if _int_value(d) is not None:
                flags |= bit
    elif spec.p == 1 and spec.q == 1:
        kind, params, p = "1f1", [spec.a[0], spec.b[0]], 0
    elif spec.p == 0 and spec.q == 1:
        kind, params, p = "0f1", [spec.b[0]], 0
    else:
        kind, params, p = "pfq", [*spec.a, *spec.b], spec.p
    raw = _core.holo_arb_jet(kind, params, p, ze, order, digits, spec.regularized, flags)
    return [CBall.from_dump(d) for d in raw]

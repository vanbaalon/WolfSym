"""HG6: the fast double-precision path for hypergeometric heads (batches, plotting).

``hyper_fast(kind, params, z)`` evaluates 2F1, 1F1, U, 0F1 (and pFq where a series is cheap) on numpy arrays of
complex doubles by a polyalgorithm in C++ (cpp/hypergeom/fast.cpp):

- 2F1: the power series where |z| is small, otherwise the cheapest convergent member of the transformation graph
  (Pfaff z/(z-1); the 1-z, 1-1/z, 1/z, 1/(1-z) connection formulas, DLMF 15.8.2-15.8.4 / A&S 15.3.6-15.3.9),
  ranked by the predicted number of terms; a connection formula is excluded when its parameter difference
  (c-a-b or a-b) is within 0.02 of an integer (the degenerate cases: the Gamma poles cancel catastrophically;
  farther off, the loss shows in the estimate); where every transformed argument is close to the unit circle
  (around e^(+-i pi/3)) or the formulas degenerate, Taylor transport of the Gauss ODE
  from 0.45 z/|z| (steps at half the distance to the singular points, passing z = 1 on the side of Im z, so the
  value is the principal branch, continuous from below on the cut).
- 1F1: series (Kummer's transformation for Re z < 0), DLMF 13.7.2 for large |z|.
- U: DLMF 13.7.3 for large |z| (exact when terminating), DLMF 13.2.42 for small |z|.
- 0F1: series, the Hankel expansion of I_(b-1)(2 sqrt z) (DLMF 10.40.5) for large |z|.
- pFq: the series for p <= q, and for p = q + 1 with |z| <= 0.75; beyond, for q+1Fq, the convergent expansion at
  infinity (DLMF 16.8.8, |z| >= 1.8, upper parameters not differing by integers) and Taylor transport of the
  generalized hypergeometric equation (order q + 1) from 0.45 z/|z| (steps of half the distance to 0 and 1, z = 1
  passed on the side of Im z: the principal branch, continuous from below on the cut). Arb has no method there, so
  points whose estimate exceeds ``tol`` are recomputed by the certified planner (``hyper_eval``) when there are at
  most ``certified_limit`` of them (a coarse subset), else flagged ``inexact`` (z = 1 itself: the planner).

Every point carries an error estimate (rounding + truncation + cancellation, see fast.cpp). Points whose
estimated relative error exceeds ``tol`` are recomputed by Arb at escalating precision (``fallback="arb"``: a
certified ball, its midpoint rounded to double) or only flagged (``fallback="flag"``): a value is never silently
wrong -- the status array says how each one was obtained. The estimate is not a proof; Arb points are.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field

import numpy as np

from .. import _core

__all__ = ["FastResult", "FAST_STATUS", "FAST_METHODS", "hyper_fast", "hyp2f1_fast", "hyp1f1_fast", "hypu_fast",
           "hyp0f1_fast", "hyppfq_fast", "hyper_fast_eval", "hyper_fast_function", "fast_head",
           "fast_evaluate_batch", "fast_reference", "FastPlanCache"]

FAST_STATUS = ("fast", "arb", "inexact", "nonfinite", "unsupported")
FAST_METHODS = ("exact", "direct", "pfaff", "one_minus_z", "inv_z", "inv_one_minus_z", "one_minus_inv_z", "ode",
                "asymptotic", "kummer", "connection", "terminating", "arb", "none", "planner")
_FALLBACK = {"flag": 0, "none": 0, "arb": 1, "reference": 2}
_KINDS = {"2f1": (2, 1), "1f1": (1, 1), "u": (1, 1), "0f1": (0, 1)}


@dataclass
class FastResult:
    """Values of a fast evaluation, one entry per point (numpy arrays of the broadcast shape of z):

    ``values`` (complex128), ``error`` (absolute error estimate; for Arb points the ball radius plus the rounding
    of the midpoint), ``status`` (indices into FAST_STATUS: fast, arb, inexact, nonfinite, unsupported),
    ``method`` (indices into FAST_METHODS). ``ok`` is True where the value meets ``tol`` (fast or Arb);
    ``certified`` where it came from Arb. ``seconds`` is the wall time."""

    values: np.ndarray
    error: np.ndarray
    status: np.ndarray
    method: np.ndarray
    tol: float
    kind: str = ""
    seconds: float = 0.0
    params: tuple = field(default=(), repr=False)

    @property
    def ok(self) -> np.ndarray:
        return self.status <= 1

    @property
    def certified(self) -> np.ndarray:
        return self.status == 1

    @property
    def relative_error(self) -> np.ndarray:
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(np.abs(self.values) > 0, self.error / np.abs(self.values),
                            np.where(self.error == 0, 0.0, np.inf))

    def counts(self) -> dict:
        out = {name: int(np.count_nonzero(self.status == i)) for i, name in enumerate(FAST_STATUS)}
        return out

    def method_counts(self) -> dict:
        return {name: int(np.count_nonzero(self.method == i)) for i, name in enumerate(FAST_METHODS)
                if np.any(self.method == i)}

    def method_names(self) -> np.ndarray:
        return np.array(FAST_METHODS, dtype=object)[self.method]

    def masked(self) -> np.ndarray:
        """The values with NaN where the status is not ok (for plotting: no silent wrong pixels)."""
        v = self.values.copy()
        v[~self.ok] = complex(math.nan, math.nan)
        return v

    @property
    def throughput(self) -> float:
        return self.values.size / self.seconds if self.seconds > 0 else math.inf

    def __len__(self):
        return int(self.values.size)

    def __repr__(self):
        c = {k: v for k, v in self.counts().items() if v}
        return f"FastResult({self.kind}, {self.values.size} points, {c}, tol={self.tol:g})"


def _threads(threads):
    if threads is None:
        return 0
    return max(1, int(threads))


def _complex_array(x) -> np.ndarray:
    return np.ascontiguousarray(np.asarray(x, dtype=np.complex128))


def hyper_fast(kind: str, params, z, *, regularized: bool = False, tol: float = 1e-12, fallback: str = "arb",
               threads=None, p: int | None = None, q: int | None = None, max_prec: int = 2048,
               method: str | None = None, certified_limit: int = 64) -> FastResult:
    """Evaluate a hypergeometric function at many complex double points.

    ``kind``: "2f1" (params a, b, c), "1f1" (a, b), "u" (a, b), "0f1" (b) or "pfq" (upper then lower, with ``p``,
    ``q``). ``params``: a sequence of the parameters (each a number, or an array broadcast against z: nearby
    parameters per point) . ``z``: a number or array. ``regularized``: the regularized form (not for U).
    ``tol``: relative tolerance of the error estimate; ``fallback``: "arb" (recompute failing points by Arb),
    "flag" (only mark them inexact) or "reference" (Arb for every point: reference values). ``threads``: worker
    threads (None: automatic for large batches). ``method``: force a 2F1 route (one of FAST_METHODS; testing).
    ``certified_limit``: q+1Fq points outside the disk (and z = 1) that the fast routes do not resolve to ``tol``
    are recomputed by the certified planner when there are at most this many (status ``arb``, method
    ``planner``; with ``fallback="arb"`` only), else they stay ``inexact``.
    """
    kind = kind.lower()
    if kind not in _KINDS and kind != "pfq":
        raise ValueError(f"unknown kind {kind!r}: use 2f1, 1f1, u, 0f1 or pfq")
    if kind == "u" and regularized:
        raise ValueError("U has no regularized form")
    if kind in _KINDS:
        p, q = _KINDS[kind]
    elif p is None or q is None:
        raise ValueError("pfq needs p and q (the numbers of upper and lower parameters)")
    params = list(params)
    if len(params) != p + q:
        raise ValueError(f"{kind} takes {p + q} parameters, got {len(params)}")
    if fallback not in _FALLBACK:
        raise ValueError("fallback must be 'arb', 'flag' or 'reference'")
    zarr = np.asarray(z, dtype=np.complex128)
    parr = [np.asarray(v, dtype=np.complex128) for v in params]
    shape = np.broadcast_shapes(zarr.shape, *(v.shape for v in parr))
    zflat = _complex_array(np.broadcast_to(zarr, shape).reshape(-1))
    n = zflat.size
    if all(v.ndim == 0 for v in parr):
        pmat = _complex_array(np.array([complex(v) for v in parr], dtype=np.complex128).reshape(1, p + q))
    else:
        pmat = _complex_array(np.stack([np.broadcast_to(v, shape).reshape(-1) for v in parr], axis=1)
                              if parr else np.zeros((1, 0)))
    values = np.empty(n, dtype=np.complex128)
    err = np.empty(n, dtype=np.float64)
    status = np.empty(n, dtype=np.int8)
    meth = np.empty(n, dtype=np.int8)
    force = -1
    if method is not None:
        if kind != "2f1":
            raise ValueError("method= forces a 2F1 route")
        force = FAST_METHODS.index(method)
    t0 = time.perf_counter()
    if n:
        _core.hyp_fast_eval(kind, int(p), int(q), pmat.view(np.float64).reshape(-1), zflat.view(np.float64),
                            bool(regularized), float(tol), _FALLBACK[fallback], _threads(threads), int(max_prec),
                            force, values.view(np.float64), err, status, meth)
    if n and kind == "pfq" and p == q + 1 and fallback == "arb" and certified_limit > 0:
        _planner_fallback(p, q, pmat, zflat, bool(regularized), float(tol), int(certified_limit), values, err,
                          status, meth)
    dt = time.perf_counter() - t0
    return FastResult(values.reshape(shape), err.reshape(shape), status.reshape(shape), meth.reshape(shape),
                      float(tol), kind, dt, tuple(params))


def _exact_number(v: complex):
    """The exact binary value of a complex double as an expression."""
    from fractions import Fraction
    from .. import api
    re, im = Fraction(v.real), Fraction(v.imag)
    e = api.rational(re.numerator, re.denominator)
    if im:
        e = e + api.rational(im.numerator, im.denominator) * api.I
    return e


def _planner_fallback(p, q, pmat, zflat, regularized, tol, limit, values, err, status, meth):
    """q+1Fq points beyond Arb's disk that the fast routes left inexact: the certified planner, if few."""
    idx = [i for i in range(zflat.size) if (status[i] == 2 or (status[i] == 4 and zflat[i] == 1))
           and abs(zflat[i]) >= 0.75
           and math.isfinite(zflat[i].real) and math.isfinite(zflat[i].imag)]
    if not idx or len(idx) > limit:
        return
    from .. import api
    from ..errors import ParameterPole, WolfSymbError
    from .numeric import hyper_eval
    digits = max(17, int(math.ceil(-math.log10(max(tol, 1e-300)))) + 3)
    for i in idx:
        row = pmat[0] if pmat.shape[0] == 1 else pmat[i]
        a = [_exact_number(complex(v)) for v in row[:p]]
        b = [_exact_number(complex(v)) for v in row[p:]]
        z = zflat[i]
        if z.imag == 0 and z.real > 1:        # the cut: continuous from below (the head's principal value)
            z = complex(z.real, 0.0)
        fn = api.hypergeometricPFQRegularized if regularized else api.hypergeometricPFQ
        F = fn(a, b, _exact_number(z))
        try:
            r = hyper_eval(F, digits=digits)
        except ParameterPole:
            status[i] = 3
            continue
        except WolfSymbError:
            continue
        v = r.value
        c = complex(v)
        if not (math.isfinite(c.real) and math.isfinite(c.imag)):
            continue
        values[i] = c
        err[i] = float(v.radius) + 2.3e-16 * abs(c)
        status[i] = 1
        meth[i] = FAST_METHODS.index("planner")


def hyp2f1_fast(a, b, c, z, **kw) -> FastResult:
    """2F1(a, b; c; z) on arrays (see hyper_fast)."""
    return hyper_fast("2f1", (a, b, c), z, **kw)


def hyp1f1_fast(a, b, z, **kw) -> FastResult:
    """Kummer's 1F1(a; b; z) on arrays (see hyper_fast)."""
    return hyper_fast("1f1", (a, b), z, **kw)


def hypu_fast(a, b, z, **kw) -> FastResult:
    """Tricomi's U(a, b, z) on arrays, principal branch (cut z <= 0, continuous from above)."""
    return hyper_fast("u", (a, b), z, **kw)


def hyp0f1_fast(b, z, **kw) -> FastResult:
    """0F1(; b; z) on arrays (see hyper_fast)."""
    return hyper_fast("0f1", (b,), z, **kw)


def hyppfq_fast(a_list, b_list, z, **kw) -> FastResult:
    """pFq(a; b; z) on arrays; (p, q) in {(0,1), (1,1), (2,1)} use the dedicated kinds."""
    a_list, b_list = list(a_list), list(b_list)
    p, q = len(a_list), len(b_list)
    for (pp, qq), kind in (((2, 1), "2f1"), ((1, 1), "1f1"), ((0, 1), "0f1")):
        if (p, q) == (pp, qq):
            return hyper_fast(kind, a_list + b_list, z, **kw)
    return hyper_fast("pfq", a_list + b_list, z, p=p, q=q, **kw)


def fast_reference(kind: str, params, z, *, digits: int = 30, **kw) -> FastResult:
    """Arb values of every point (relative radius <= 10^-digits), rounded to double: the oracle of H-B01."""
    return hyper_fast(kind, params, z, tol=10.0 ** (-digits), fallback="reference", **kw)


# ------------------------------------------------------------------------------------------------- expressions

def _num(e) -> complex | None:
    from .. import api
    if e.kind == "number":
        try:
            return complex(e.to_python())
        except (TypeError, ValueError):
            pass
    if api.free_symbols(e):
        return None
    try:
        return complex(api.evaluate(e, backend="arb", digits=20))
    except Exception:  # noqa: BLE001 - not a number
        return None


def fast_head(expr):
    """(kind, p, q, params as complex, z expression, regularized) of a hypergeometric head; parameters must be
    numeric (exact or closed numeric expressions), the argument may be symbolic. None for other expressions."""
    from .continuation import hyper_spec
    from ..errors import UnsupportedDomainError
    try:
        spec = hyper_spec(expr)
    except (UnsupportedDomainError, TypeError, AttributeError):
        return None
    vals = [_num(x) for x in (*spec.a, *spec.b)]
    if any(v is None for v in vals):
        return None
    if spec.kind == "u":
        return "u", 1, 1, vals, spec.z, False
    pq = (spec.p, spec.q)
    kind = {(2, 1): "2f1", (1, 1): "1f1", (0, 1): "0f1"}.get(pq, "pfq")
    return kind, spec.p, spec.q, vals, spec.z, spec.regularized


def hyper_fast_eval(expr, z_values=None, **kw) -> FastResult:
    """The fast path for a head with numeric parameters (hypergeometric2F1(1/3, 1/2, 5/4, z), ...): at the array
    ``z_values`` (the head's argument must then be a symbol, or ``z_values`` is None and the argument numeric)."""
    from .. import api
    d = fast_head(api._as_expr(expr))
    if d is None:
        raise ValueError("hyper_fast_eval: a hypergeometric head with numeric parameters is required")
    kind, p, q, vals, zexpr, reg = d
    if z_values is None:
        zv = _num(zexpr)
        if zv is None:
            raise ValueError("hyper_fast_eval: give z_values for a symbolic argument")
        z_values = zv
    elif zexpr is not None and zexpr.kind != "symbol":
        raise ValueError("hyper_fast_eval: z_values needs a head whose argument is a symbol")
    return hyper_fast(kind, vals, z_values, regularized=reg, p=p, q=q, **kw)


def hyper_fast_function(expr, **kw):
    """A vectorised callable z -> FastResult for a head with numeric parameters and a symbolic argument (the
    sampling hook of viz.hypergeometric)."""
    from .. import api
    d = fast_head(api._as_expr(expr))
    if d is None:
        raise ValueError("hyper_fast_function: a hypergeometric head with numeric parameters is required")
    kind, p, q, vals, zexpr, reg = d

    def f(z):
        return hyper_fast(kind, vals, z, regularized=reg, p=p, q=q, **kw)
    f.kind, f.params, f.regularized = kind, vals, reg
    return f


class FastPlanCache:
    """Plans for nearby evaluations (H-B17): the parsed head (kind, parameters, regularized flag) keyed by the
    expression, so a batch over many nearby expressions parses each distinct head once and evaluates all points
    of one kind and parameter count in a single vectorised call."""

    def __init__(self, maxsize: int = 4096):
        self._plans: dict = {}
        self.maxsize = maxsize
        self.hits = self.misses = 0

    def plan(self, expr):
        key = expr
        if key in self._plans:
            self.hits += 1
            return self._plans[key]
        self.misses += 1
        d = fast_head(expr)
        if len(self._plans) >= self.maxsize:
            self._plans.pop(next(iter(self._plans)))
        self._plans[key] = d
        return d

    def evaluate(self, exprs, **kw) -> FastResult:
        """Values of many heads with numeric arguments: grouped by (kind, p, q, regularized), one call per group."""
        from .. import api
        exprs = [api._as_expr(e) for e in exprs]
        n = len(exprs)
        out_v = np.full(n, complex(math.nan, math.nan))
        out_e = np.full(n, math.inf)
        out_s = np.full(n, 4, dtype=np.int8)
        out_m = np.full(n, FAST_METHODS.index("none"), dtype=np.int8)
        groups: dict = {}
        t0 = time.perf_counter()
        for i, e in enumerate(exprs):
            d = self.plan(e)
            if d is None:
                v = _num(e) if not api.free_symbols(e) else None
                if v is not None:          # folded to a number (z = 0, terminating with exact args)
                    out_v[i], out_e[i], out_s[i], out_m[i] = v, 0.0, 0, FAST_METHODS.index("exact")
                continue
            kind, p, q, vals, zexpr, reg = d
            zv = _num(zexpr) if zexpr is not None else None
            if zv is None:
                continue
            groups.setdefault((kind, p, q, reg), []).append((i, vals, zv))
        for (kind, p, q, reg), items in groups.items():
            idx = np.array([i for i, _, _ in items])
            zs = np.array([zv for _, _, zv in items], dtype=np.complex128)
            P = np.array([v for _, v, _ in items], dtype=np.complex128).reshape(len(items), p + q)
            r = hyper_fast(kind, [P[:, j] for j in range(p + q)], zs, regularized=reg, p=p, q=q, **kw)
            out_v[idx], out_e[idx], out_s[idx], out_m[idx] = r.values, r.error, r.status, r.method
        return FastResult(out_v, out_e, out_s, out_m, kw.get("tol", 1e-12), "mixed", time.perf_counter() - t0)


# ------------------------------------------------------------------------------------------------- evaluate_batch

_BATCH_OF_FAST = {0: 0, 1: 0, 2: 4, 3: 2, 4: 3}   # fast status -> api.BATCH_STATUS index


def fast_evaluate_batch(outputs, inputs, points, digits: int = 12, *, tol: float | None = None, threads=None,
                        fallback: str = "arb"):
    """``evaluate_batch`` through the fast path, for outputs that are hypergeometric heads with numeric parameters
    and whose arguments (and possibly parameters) are inputs or numbers; returns an api.BatchResult, or None when
    an output does not fit (the caller then uses the certified batch evaluator).

    Statuses: fast points are ``finite`` with ``certified=False`` and the error estimate as radius; Arb points are
    ``finite`` with ``certified=True`` (the Arb radius plus the rounding of the midpoint); points that reach
    neither are ``precisionExhausted`` (value and estimate kept), poles ``nonfinite``, no method ``unsupported``.
    ``digits`` (at most 15) sets tol = 10^-digits unless ``tol`` is given."""
    from .. import api
    from .continuation import hyper_spec
    from ..errors import UnsupportedDomainError
    outputs = [outputs] if isinstance(outputs, api.Expr) else [api._as_expr(o) for o in outputs]
    if not outputs or digits > 15:
        return None
    ctx = outputs[0].context
    inputs = [api._as_expr(v, ctx) for v in inputs]
    pos = {v: i for i, v in enumerate(inputs)}
    rows = [[complex(v) for v in row] for row in points]
    npts = len(rows)
    cols = np.array(rows, dtype=np.complex128).reshape(npts, len(inputs)) if npts else np.zeros((0, len(inputs)))
    if tol is None:
        tol = 10.0 ** (-digits)
    plans = []
    for o in outputs:
        try:
            spec = hyper_spec(o)
        except (UnsupportedDomainError, TypeError, AttributeError):
            return None
        args = [*spec.a, *spec.b, spec.z]
        cols_of = []
        for a in args:
            if a in pos:
                cols_of.append(("input", pos[a]))
                continue
            v = _num(a)
            if v is None:
                return None
            cols_of.append(("const", v))
        kind = "u" if spec.kind == "u" else {(2, 1): "2f1", (1, 1): "1f1", (0, 1): "0f1"}.get((spec.p, spec.q), "pfq")
        plans.append((kind, spec.p, spec.q, spec.regularized, cols_of))
    flat = []
    results = []
    for kind, p, q, reg, cols_of in plans:
        vals = [cols[:, c] if t == "input" else c for t, c in cols_of]
        r = hyper_fast(kind, vals[:-1], vals[-1] if npts else np.zeros(0), regularized=reg, p=p, q=q, tol=tol,
                       threads=threads, fallback=fallback)
        results.append(r)
    for i in range(npts):
        for r in results:
            v, e, s = complex(np.ravel(r.values)[i]), float(np.ravel(r.error)[i]), int(np.ravel(r.status)[i])
            st = _BATCH_OF_FAST[s]
            fin = s in (0, 1, 2) and math.isfinite(v.real) and math.isfinite(v.imag)
            msg = {0: "", 1: "", 2: "fast path and Arb fallback above the tolerance",
                   3: "pole or singular point", 4: "no numerical method for this point"}[s]
            if s == 0:
                msg = f"fast double-precision path ({FAST_METHODS[int(np.ravel(r.method)[i])]}); error estimated"
            re_s = repr(v.real) if fin else "nan"
            im_s = repr(v.imag) if fin else "nan"
            exact = s == 0 and e == 0.0 and FAST_METHODS[int(np.ravel(r.method)[i])] == "exact"
            flat.append((re_s, im_s, v.real if fin else math.nan, v.imag if fin else math.nan,
                         e if fin else math.inf, s == 1 or exact, st, msg))
    return api.BatchResult(flat, npts, len(outputs), digits)

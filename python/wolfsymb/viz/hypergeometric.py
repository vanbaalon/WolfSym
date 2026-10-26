"""Visual analysis of hypergeometric germs (HG6; HGE-1 §15 item 10).

Figures for a hypergeometric function F (a head with numeric parameters, e.g. hypergeometric2F1(1, 1, 2, z)):

- ``hyper_complex_plot``: domain coloring (or |F|, Re, Im, arg) of the principal branch sampled by the fast
  double-precision path (hypergeom.fast, Arb fallback; points that reach neither are left blank, never guessed),
  with the singular points of the ODE (local exponents in the metadata) and the branch cuts of the principal
  branch (2F1/q+1Fq: (1, inf), continuous from below; U: (-inf, 0], continuous from above).
- ``hyper_path``: a ContinuationPath followed by certified transport (knots: Arb balls from the engine's Taylor
  transport, cpp/holonomic) with a dense FP64 curve between the knots; the path's winding word and the sheet of
  the end germ.
- ``hyper_plane``: the complex plane with the path drawn on it (segments colored by the certified ball radius,
  direction arrows, the winding word), ``hyper_path_values`` (Re/Im/|F| and the unwrapped argument along the
  path), ``hyper_certainty`` (log10 relative radius along the path).
- ``hyper_monodromy_figure``: the certified monodromy matrix around a singular point (entries recognized as
  rational multiples of 2 pi i or exp(2 pi i lambda) where they are).
- ``hyper_sheets``: the values at a base point after k = -K..K loops (e.g. 2F1(1,1;2;z) around 1: steps of
  -2 pi i / z0).
- ``hyper_riemann``: a Riemann-sheet view: the complex laboratory of viz.complex_lab when F has an elementary
  closed form it can lift (log/power), otherwise sheets F_k = e_0 Phi(b -> z) T^k Y_F(b) (certified monodromy T in
  jets at the base point b, FP64 transport of the fundamental matrix Phi) as 3D meshes over the plane slit along
  the rays from the singular points away from b, with the lifted path.
- ``hyper_explorer``: all of the above for one germ in one linked document.
- ``appell_f1_slice``: Appell F1 on a real (x, y) slice with the singular locus x y (x-1)(y-1)(x-y) = 0 and the
  convergence square, plus the complex x-plane at fixed y0.

Every figure records how its numbers were obtained in ``data_context`` (trust: fast estimates vs Arb balls vs
certified transport). Tests inspect the specs (tests/unit/test_viz_hypergeometric.py); nothing here renders.
"""

from __future__ import annotations

import cmath
import math
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np

from .. import api
from ..hypergeom.fast import FAST_METHODS, FAST_STATUS, hyper_fast

__all__ = ["hyper_complex_plot", "hyper_plot", "delegate_complex", "delegate_plot", "hyper_path", "HyperPath", "hyper_plane", "hyper_path_values",
           "hyper_certainty", "hyper_monodromy_figure", "hyper_sheets", "hyper_riemann", "hyper_explorer",
           "appell_f1_slice", "appell_f1_values", "sheet_values"]

_COLORS = ["#3067c9", "#b94d31", "#168574", "#8354ac", "#a17e17", "#bd4480", "#4e7c91"]
_CUT = "#1d1d1d"
_LIMIT = 1e12          # values beyond this are left blank in plots (poles, overflow)


# ================================================================================================== description

@dataclass
class _Info:
    spec: object
    system: object
    kind: str
    p: int
    q: int
    params: list
    regularized: bool
    variable: object
    singular: list            # exact points (QQi) of the ODE, finite
    branch: list              # singular points that are branch points of the principal branch
    cuts: list                # (start, direction) of the principal cuts
    convention: str
    label: str


def _cnum(e) -> complex:
    if e.kind == "number":
        return complex(e.to_python())
    return complex(api.evaluate(e, backend="arb", digits=20))


def _info(F) -> _Info:
    from ..hypergeom.continuation import _need_qqi, hyper_spec, hyper_system
    spec = hyper_spec(F)
    system = hyper_system(spec)
    params = [_cnum(x) for x in (*spec.a, *spec.b)]
    z = spec.z if (spec.z is not None and spec.z.kind == "symbol") else api.symbol("z")
    sing = [_need_qqi(s) for s in system.singular_points()]
    if spec.kind == "u":
        kind, cuts, branch = "u", [(0j, -1 + 0j)], [s for s in sing if complex(s) == 0]
        conv = "principal branch, cut z in (-inf, 0], continuous from above"
    else:
        kind = {(2, 1): "2f1", (1, 1): "1f1", (0, 1): "0f1"}.get((spec.p, spec.q), "pfq")
        if spec.p == spec.q + 1:
            cuts, branch = [(1 + 0j, 1 + 0j)], [s for s in sing if complex(s) == 1]
            conv = "principal branch, cut z in (1, inf), continuous from below"
        else:
            cuts, branch = [], []
            conv = "entire in z (0 is a regular singular point of the ODE where F is analytic)"
    label = api.latex(spec.head(z))
    return _Info(spec, system, kind, spec.p, spec.q, params, spec.regularized, z, sing, branch, cuts, conv, label)


def _fast(info: _Info, Z, tol=1e-10, threads=None):
    return hyper_fast(info.kind, info.params, Z, regularized=info.regularized, p=info.p, q=info.q, tol=tol,
                      threads=threads)


def _as_path(path):
    from ..hypergeom.continuation import ContinuationPath
    return path if isinstance(path, ContinuationPath) else ContinuationPath(list(path))


def _default_path(info: _Info):
    from ..hypergeom.continuation import ContinuationPath
    if info.kind == "u":
        return ContinuationPath.circle(centre=0, through=1, vertices=16)
    if info.p == info.q + 1:
        return ContinuationPath.circle(centre=1, through=Fraction(1, 2), vertices=16)
    return ContinuationPath([0, Fraction(3, 2) + Fraction(1, 2) * 1j, 2j])


def _base_point(info: _Info):
    from ..hypergeom.continuation import QQi
    return QQi(1) if info.kind == "u" else QQi(Fraction(1, 2))


def _around_default(info: _Info):
    if info.kind == "u":
        return 0
    return 1 if info.p == info.q + 1 else None


# ================================================================================================== primitives

def _xy(c) -> list:
    c = complex(c)
    return [float(c.real), float(c.imag)]


def _clip_ray(s: complex, d: complex, xr, yr):
    """The part of the ray s + t d (t >= 0) inside the box, or None."""
    t0, t1 = 0.0, math.inf
    for (lo, hi), sv, dv in (((xr[0], xr[1]), s.real, d.real), ((yr[0], yr[1]), s.imag, d.imag)):
        if dv == 0:
            if not lo <= sv <= hi:
                return None
            continue
        a, b = (lo - sv) / dv, (hi - sv) / dv
        a, b = min(a, b), max(a, b)
        t0, t1 = max(t0, a), min(t1, b)
    if t1 <= t0 or not math.isfinite(t1):
        return None
    return s + t0 * d, s + t1 * d


def _cut_primitives(info: _Info, xr, yr):
    from .scene import line, text
    out = []
    for s, d in info.cuts:
        seg = _clip_ray(s, d, xr, yr)
        if seg is None:
            continue
        a, b = seg
        out.append(line([[a.real, a.imag], [b.real, b.imag]], stroke=_CUT, width=2.5, dash=(7, 4),
                        name="branch cut",
                        metadata={"kind": "branch_cut", "start": [s.real, s.imag], "direction": [d.real, d.imag],
                                  "convention": info.convention}))
        mid = a + 0.55 * (b - a)
        out.append(text(r"\text{cut}", [mid.real, mid.imag], offset=(0, -12), font_size=11, stroke=_CUT,
                        name="cut label", metadata={"kind": "label"}))
    return out


def _exponents(info: _Info, s):
    try:
        ex = info.system.exponent_candidates(s.expr())
        return [api.to_text(e) for e in ex]
    except Exception:  # noqa: BLE001 - informational only
        return []


def _singular_primitives(info: _Info, xr, yr):
    from .scene import point, text
    out = []
    for s in info.singular:
        c = complex(s)
        if not (xr[0] <= c.real <= xr[1] and yr[0] <= c.imag <= yr[1]):
            continue
        is_branch = s in info.branch
        out.append(point([c.real, c.imag], size=8 if is_branch else 6, fill="#ffffff" if is_branch else "#1d1d1d",
                         stroke="#1d1d1d", width=2, name="singular point",
                         metadata={"kind": "singular_point", "point": str(s), "branch_point": is_branch,
                                   "local_exponents": _exponents(info, s)}))
        out.append(text(f"z = {s}", [c.real, c.imag], offset=(0, 16), font_size=12, math=False,
                        name="singular label", metadata={"kind": "label"}))
    return out


def _grid(xr, yr, resolution):
    nx = int(resolution)
    ny = int(max(8, min(4 * nx, round(nx * (yr[1] - yr[0]) / (xr[1] - xr[0])))))
    xs = xr[0] + (np.arange(nx) + 0.5) * (xr[1] - xr[0]) / nx
    ys = yr[0] + (np.arange(ny) + 0.5) * (yr[1] - yr[0]) / ny
    return xs, ys, xs[None, :] + 1j * ys[:, None]


def _rows(values, ok):
    rows = []
    for vrow, okrow in zip(values, ok):
        rows.append([complex(v) if (o and math.isfinite(v.real) and math.isfinite(v.imag) and abs(v) < _LIMIT)
                     else None for v, o in zip(vrow, okrow)])
    return rows


def _heat_figure(values, ok, xr, yr, component, *, title, label, metadata, width=760, height=600):
    from .scientific import complex_heatmap
    rows = _rows(values, ok)
    if not any(v is not None for r in rows for v in r):
        raise ValueError("no point of the plot could be evaluated")
    return complex_heatmap(rows, x=list(xr), y=list(yr), component="abs" if component == "phase" else component,
                           domain_coloring=component == "phase", title=title, xlabel=r"\Re z", ylabel=r"\Im z",
                           label=label, metadata=metadata, width=width, height=height)


# ================================================================================================== complex plot

def hyper_complex_plot(F, *, x=(-2.5, 2.5), y=(-2.0, 2.0), resolution=80, component="phase", tol=1e-10,
                       threads=None, cuts=True, singular=True, title=None, width=760, height=600, metadata=None):
    """The principal branch of a hypergeometric head over a rectangle, sampled by the fast path.

    ``component``: "phase" (domain coloring), "abs", "logabs", "re", "im" or "arg". Points whose fast estimate
    exceeds ``tol`` are recomputed by Arb; points that reach neither (or poles) stay blank. ``cuts``/``singular``
    draw the principal cuts and the singular points of the ODE. The figure's data_context records the counts of
    statuses and routes (plus ``metadata``, a dict of extra entries)."""
    info = _info(F)
    xr, yr = (float(x[0]), float(x[1])), (float(y[0]), float(y[1]))
    _, _, Z = _grid(xr, yr, resolution)
    r = _fast(info, Z, tol=tol, threads=threads)
    meta = {"kind": "hypergeometric complex plot", "function": info.label, "branch": info.convention,
            "sampler": "wolfsymb.hypergeom.fast (FP64 polyalgorithm, Arb fallback)", "tol": tol,
            "status": r.counts(), "methods": r.method_counts(),
            "trust": "fast points: estimated error <= tol (not a proof); Arb points: certified balls; blank: "
                     "neither (pole, no method)", **(metadata or {})}
    fig = _heat_figure(r.values, r.ok, xr, yr, component, title=title if title is not None else info.label,
                       label=info.label, metadata=meta, width=width, height=height)
    prims = (_cut_primitives(info, xr, yr) if cuts else []) + (_singular_primitives(info, xr, yr) if singular else [])
    return fig.with_primitives(*prims) if prims else fig


def hyper_plot(F, *, x=(-1.0, 0.95), samples=400, components=("re", "im"), tol=1e-10, threads=None, title=None,
               width=760, height=480, metadata=None):
    """F along a real interval by the fast path: one line per component ("re", "im", "abs", "arg"); points that
    fail are gaps (None)."""
    from .composition import overlay
    from .scientific import list_line
    info = _info(F)
    xs = np.linspace(float(x[0]), float(x[1]), int(samples))
    r = _fast(info, xs.astype(complex), tol=tol, threads=threads)
    figs = []
    fn = {"re": lambda v: v.real, "im": lambda v: v.imag, "abs": abs, "arg": cmath.phase}
    names = {"re": r"\Re", "im": r"\Im", "abs": r"\left|\cdot\right|", "arg": r"\arg"}
    meta = {"kind": "hypergeometric line plot", "function": info.label, "status": r.counts(), "tol": tol,
            **(metadata or {})}
    for i, c in enumerate(components):
        pts = [[float(t), float(fn[c](v))] if (o and abs(v) < _LIMIT) else None
               for t, v, o in zip(xs, r.values, r.ok)]
        figs.append(list_line(pts, color=_COLORS[i % len(_COLORS)], label=f"{names[c]}\\,F", metadata=meta,
                              xlabel=api.latex(info.variable), ylabel="F", width=width, height=height,
                              title=title if title is not None else info.label))
    return figs[0] if len(figs) == 1 else overlay(*figs, title=title if title is not None else info.label)


# ================================================================================================== delegation

# viz.complex_plot / complex_density / plot of a single hypergeometric head with numeric parameters: the browser
# cannot evaluate the heads, so these figures are drawn here from fast-path samples (data, not a program).
_DELEGATE_COMMON = {"title", "width", "height", "tol", "threads"}
_DELEGATE_COSMETIC = {"colors", "show_colorbar", "label", "theme", "quality", "xlabel", "ylabel", "labels"}


def _delegable(expression, variable=None):
    """The head if ``expression`` is one hypergeometric head (2F1, 1F1, U, 0F1, pFq, regularized forms) with numeric
    parameters whose argument is a symbol (``variable`` when given); else None."""
    from ..hypergeom.fast import fast_head
    if isinstance(expression, (list, tuple)):
        if len(expression) != 1:
            return None
        expression = expression[0]
    if not isinstance(expression, api.Expr) or expression.kind != "call":
        return None
    try:
        d = fast_head(expression)
    except Exception:  # noqa: BLE001 - not a head we can sample
        return None
    if d is None or d[4] is None or d[4].kind != "symbol":
        return None
    if variable is not None and d[4] != variable:
        return None
    return expression


def _check_options(options, allowed, what):
    extra = sorted(set(options) - allowed - _DELEGATE_COSMETIC)
    if extra:
        raise ValueError(f"{what} of a hypergeometric head is drawn by viz.hypergeometric from fast-path samples "
                         f"(the browser cannot evaluate the head); unsupported options: {', '.join(extra)}")


def delegate_complex(expression, component, options):
    """The figure for viz.complex_plot (``component="phase"``) / complex_density (``"abs"``, ``"re"``, ``"im"``,
    ``"arg"``; ``norm="log"`` with "abs" gives ``"logabs"``) when ``expression`` is a single hypergeometric head with
    numeric parameters and a symbolic argument: ``hyper_complex_plot`` (principal branch, cuts, singular points).
    None when the expression is not such a head (or sliders are requested), so the caller proceeds as before."""
    options = dict(options)
    if options.get("parameters"):
        return None
    F = _delegable(expression, options.pop("variable", None))
    if F is None:
        return None
    if options.pop("norm", "linear") == "log" and component == "abs":
        component = "logabs"
    _check_options(options, {"x", "y", "resolution"} | _DELEGATE_COMMON, "complex_plot")
    kw = {k: options[k] for k in ("x", "y", "resolution", "title", "width", "height", "tol", "threads")
          if k in options}
    src = "viz.complex_plot" if component == "phase" else "viz.complex_density"
    return hyper_complex_plot(F, component=component, metadata={"delegated_from": src}, **kw)


def delegate_plot(expressions, variable, domain, options):
    """The figure for viz.plot of a single hypergeometric head over a real interval: ``hyper_plot`` (fast-path
    samples; Re, and Im where F is not real on the interval). None when not applicable."""
    if options.get("parameters"):
        return None
    F = _delegable(expressions, variable)
    if F is None or domain is None:
        return None
    opts = {k: v for k, v in options.items() if k != "parameters" and v is not None}
    _check_options(opts, {"samples", "exclusions"} | _DELEGATE_COMMON, "plot")
    info = _info(F)
    x = (float(domain[0]), float(domain[1]))
    probe = _fast(info, np.linspace(x[0], x[1], 97).astype(complex))
    vals = probe.values[probe.ok]
    real = vals.size == 0 or bool(np.all(np.abs(vals.imag) <= 1e-12 * np.maximum(1.0, np.abs(vals))))
    kw = {k: opts[k] for k in ("samples", "title", "width", "height", "tol", "threads") if k in opts}
    return hyper_plot(F, x=x, components=("re",) if real else ("re", "im"), metadata={"delegated_from": "viz.plot"},
                      **kw)


# ================================================================================================== FP64 transport

class _NumODE:
    """sum p_k(z) D^k with complex double coefficients; RK4 transport of jets / fundamental matrices."""

    def __init__(self, system):
        self.P = [np.array([_cnum(c) for c in row] or [0j], dtype=complex) for row in system.p]
        self.r = len(self.P) - 1

    def _poly(self, k, z):
        c = self.P[k]
        out = np.zeros_like(z, dtype=complex)
        for coef in c[::-1]:
            out = out * z + coef
        return out

    def rhs(self, z, Y, dz):
        """dY/dt for z(t), Y shape (..., r, m)."""
        r = self.r
        out = np.empty_like(Y)
        out[..., :-1, :] = Y[..., 1:, :]
        lead = self._poly(r, z)
        acc = np.zeros_like(Y[..., 0, :])
        for k in range(r):
            acc = acc + self._poly(k, z)[..., None] * Y[..., k, :]
        out[..., -1, :] = -acc / lead[..., None]
        return out * dz[..., None, None]

    def transport(self, z0, z1, Y0, steps):
        """RK4 along the segments z0 -> z1 (arrays broadcast), from Y0 (..., r, m); returns Y at z1."""
        z0 = np.asarray(z0, dtype=complex)
        z1 = np.asarray(z1, dtype=complex)
        dz = z1 - z0
        Y = np.array(Y0, dtype=complex)
        h = 1.0 / steps
        for i in range(steps):
            t = i * h
            za = z0 + t * dz
            k1 = self.rhs(za, Y, dz)
            k2 = self.rhs(za + 0.5 * h * dz, Y + 0.5 * h * k1, dz)
            k3 = self.rhs(za + 0.5 * h * dz, Y + 0.5 * h * k2, dz)
            k4 = self.rhs(za + h * dz, Y + h * k3, dz)
            Y = Y + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        return Y

    def samples(self, z0, z1, y0, n, sub=8):
        """n + 1 samples (including both ends) of the jet along z0 -> z1 from the jet y0 (r,)."""
        out = [np.array(y0, dtype=complex)]
        Y = np.array(y0, dtype=complex).reshape(self.r, 1)
        for i in range(n):
            a = z0 + (z1 - z0) * i / n
            b = z0 + (z1 - z0) * (i + 1) / n
            Y = self.transport(a, b, Y, sub)
            out.append(Y[:, 0].copy())
        return out


def _segment_distance(p, a, b):
    """Distance from the points p (array) to the segments a -> b (arrays)."""
    d = b - a
    L2 = np.abs(d) ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        t = np.where(L2 > 0, ((p - a) * np.conj(d)).real / L2, 0.0)
    t = np.clip(t, 0, 1)
    return np.abs(p - (a + t * d))


def _fundamental(ode: _NumODE, b: complex, Z, singular, accuracy=48):
    """Phi(b -> z) for every z in the array Z along straight segments (grouped by the number of RK4 steps)."""
    Z = np.asarray(Z, dtype=complex)
    flat = Z.reshape(-1)
    n = flat.size
    r = ode.r
    out = np.full((n, r, r), np.nan + 0j)
    if not singular:
        dmin = np.full(n, 1.0)
    else:
        dmin = np.min([_segment_distance(np.full(n, s), np.full(n, b), flat) for s in singular], axis=0)
    L = np.abs(flat - b)
    need = np.ceil(accuracy * L / np.maximum(dmin, 1e-9)).astype(int)
    ok = dmin > 1e-3
    need = np.clip(need, 4, 4096)
    bins = 2 ** np.ceil(np.log2(need)).astype(int)
    for steps in np.unique(bins[ok]):
        idx = np.flatnonzero(ok & (bins == steps))
        Y0 = np.broadcast_to(np.eye(r, dtype=complex), (idx.size, r, r)).copy()
        out[idx] = ode.transport(np.full(idx.size, b), flat[idx], Y0, int(steps))
    return out.reshape(Z.shape + (r, r))


# ================================================================================================== path data

def _qq(z):
    from ..hypergeom.continuation import _approx_qqi, _need_qqi
    try:
        return _need_qqi(z)
    except Exception:  # noqa: BLE001
        return _approx_qqi(complex(z))


def _word_latex(word, singular):
    if not word:
        return r"\text{trivial word}"
    parts = []
    for idx, e in word:
        s = singular[idx] if idx < len(singular) else idx
        parts.append(f"\\gamma_{{{s}}}" + ("" if e == 1 else "^{-1}"))
    return r"\,".join(parts)


@dataclass
class HyperPath:
    """A hypergeometric function continued along a path: certified knots + a dense FP64 curve.

    ``points`` (path vertices, complex), ``knot_s`` (path fraction of each vertex), ``knot_values`` (complex
    midpoints), ``knot_radius`` (absolute ball radii), ``knot_relative`` (radius / |value|), ``s``, ``z``,
    ``values`` (the dense curve), ``word`` (the path's reduced word around the singular points, (index, +-1)),
    ``word_latex``, ``sheet`` (the end germ's sheet: word from the root), ``germ`` (the end Germ, certified),
    ``start`` (the principal germ at the first point), ``dense_mismatch`` (max relative difference between the
    FP64 curve and the next certified knot: a consistency check of the dense curve)."""

    function: str
    points: list
    knot_s: np.ndarray
    knot_values: np.ndarray
    knot_radius: np.ndarray
    knot_relative: np.ndarray
    s: np.ndarray
    z: np.ndarray
    values: np.ndarray
    word: tuple
    word_latex: str
    sheet: object
    germ: object
    start: object
    singular: list
    digits: int
    dense_mismatch: float
    info: dict = field(default_factory=dict)

    @property
    def end_value(self) -> complex:
        return complex(self.knot_values[-1])

    def to_dict(self) -> dict:
        return {"function": self.function, "points": [[p.real, p.imag] for p in self.points],
                "knots": [{"s": float(s), "value": [v.real, v.imag], "radius": float(r)}
                          for s, v, r in zip(self.knot_s, self.knot_values, self.knot_radius)],
                "word": [list(w) for w in self.word], "sheet": self.sheet.describe(), "digits": self.digits,
                "dense_mismatch": self.dense_mismatch}


def _apply(M, jet):
    """The certified transition matrix M (BallMatrix) applied to a jet of CBalls, in exact ball arithmetic."""
    r = len(jet)
    out = []
    for i in range(r):
        acc = M[i, 0] * jet[0]
        for j in range(1, r):
            acc = acc + M[i, j] * jet[j]
        out.append(acc)
    return out


def hyper_path(F, path=None, *, digits=20, samples=10):
    """Continue F along ``path`` (a ContinuationPath or a list of exact points; default: a loop around the branch
    point) and return a HyperPath: the principal germ at the first point is carried vertex by vertex by the
    engine's certified Taylor transport (one transition per segment, the jet as a column of Arb balls), and a dense
    FP64 RK4 curve with ``samples`` points per segment starts from each knot's midpoint jet."""
    from ..hypergeom.continuation import _connect
    from ..hypergeom.germ import Germ, hyper_germ
    info = _info(F)
    path = _default_path(info) if path is None else _as_path(path)
    pts = list(path.points)
    g0 = hyper_germ(info.spec, at=pts[0], digits=digits)
    system = info.system
    r = system.order
    jets = [list(g0.jet)]
    for i, (a, b) in enumerate(zip(pts, pts[1:])):
        if i == 0 and info.spec.kind == "pfq" and complex(a) == 0:
            # from the root z = 0 (a singular point of the ODE where F is analytic): the principal germ at the
            # next vertex is the continuation along this segment
            jets.append(list(hyper_germ(info.spec, at=b, digits=digits).jet))
            continue
        jets.append(_apply(_connect(system, [a, b], None, None, None, digits), jets[-1]))
    full = g0.path + path
    germ = Germ(info.spec, system, full, jets[-1], digits,
                {"steps": [f"principal germ at {pts[0]}", f"certified transport along {path}"]})
    pc = np.array([complex(p) for p in pts])
    seg = np.abs(np.diff(pc))
    total = float(seg.sum()) if seg.size else 1.0
    knot_s = np.concatenate([[0.0], np.cumsum(seg) / (total or 1.0)])
    kv = np.array([complex(j[0].mid) for j in jets])
    krad = np.array([float(j[0].radius) for j in jets])
    with np.errstate(divide="ignore", invalid="ignore"):
        krel = np.where(np.abs(kv) > 0, krad / np.abs(kv), np.inf)
    ode = _NumODE(system)
    S, Zs, V = [0.0], [pc[0]], [kv[0]]
    mismatch = 0.0
    for i in range(len(pts) - 1):
        y0 = [complex(c.mid) for c in jets[i]]
        if i == 0 and info.spec.kind == "pfq" and pc[0] == 0:
            # from the root: the principal values along the segment (fast path), the ODE is singular at 0
            zs = pc[0] + (pc[1] - pc[0]) * np.arange(int(samples) + 1) / int(samples)
            fv = _fast(info, zs).values
            sm = [np.array([v]) for v in fv]
        else:
            sm = ode.samples(pc[i], pc[i + 1], y0, int(samples))
        for k in range(1, len(sm)):
            S.append(knot_s[i] + (knot_s[i + 1] - knot_s[i]) * k / samples)
            Zs.append(pc[i] + (pc[i + 1] - pc[i]) * k / samples)
            V.append(sm[k][0])
        if abs(kv[i + 1]) > 0:
            mismatch = max(mismatch, abs(sm[-1][0] - kv[i + 1]) / abs(kv[i + 1]))
    sing = [complex(s) for s in info.singular]
    from ..hypergeom.continuation import QQi
    word = path.word(system.singular_points(), root=QQi(0) if info.spec.kind == "pfq" else None)
    return HyperPath(info.label, [complex(p) for p in pc], knot_s, kv, krad, krel, np.array(S), np.array(Zs), np.array(V), word,
                     _word_latex(word, [str(s) for s in info.singular]), germ.sheet, germ, g0, sing, digits,
                     float(mismatch), {"convention": info.convention})


def _certainty_color(rel: float, digits: int) -> str:
    """green (radius far below 10^-digits) -> amber -> red (few correct digits)."""
    if not math.isfinite(rel) or rel <= 0:
        return "#168574" if rel == 0 else "#b3261e"
    d = -math.log10(rel)
    if d >= digits:
        return "#168574"
    if d >= 0.6 * digits:
        return "#a17e17"
    return "#b3261e"


def _path_primitives(hp: HyperPath, digits: int):
    from .scene import arrow, line, point, text
    out = []
    pts = hp.points
    nseg = len(pts) - 1
    per = (len(hp.z) - 1) // max(1, nseg)
    for i in range(nseg):
        zz = hp.z[i * per:(i + 1) * per + 1]
        rel = float(max(hp.knot_relative[i], hp.knot_relative[i + 1]))
        color = _certainty_color(rel, digits)
        out.append(line([_xy(c) for c in zz], stroke=color, width=3, name="continuation path",
                        metadata={"kind": "path_segment", "segment": i, "relative_radius": rel,
                                  "accuracy_digits": (-math.log10(rel) if 0 < rel < math.inf else None)}))
        if nseg <= 24 or i % max(1, nseg // 12) == 0:
            a, b = pts[i], pts[i + 1]
            m0, m1 = a + 0.45 * (b - a), a + 0.6 * (b - a)
            out.append(arrow(_xy(m0), _xy(m1), head_size=8, stroke=color, width=2,
                             name="path direction", metadata={"kind": "path_direction", "segment": i}))
    s, e = pts[0], pts[-1]
    out.append(point(_xy(s), size=7, fill="#3067c9", stroke="#ffffff", width=1.5, name="path start",
                     metadata={"kind": "path_start", "value": _xy(hp.knot_values[0])}))
    out.append(point(_xy(e), size=7, fill="#b94d31", stroke="#ffffff", width=1.5, name="path end",
                     metadata={"kind": "path_end", "value": _xy(hp.end_value),
                               "sheet": hp.sheet.describe()}))
    out.append(text(hp.word_latex, _xy(e), offset=(18, -18), font_size=13, name="winding word",
                    metadata={"kind": "winding_word", "word": [list(w) for w in hp.word],
                              "sheet": hp.sheet.describe()}))
    return out


def _bounds_for(points, singular, pad=0.6):
    xs = [p.real for p in points] + [s.real for s in singular]
    ys = [p.imag for p in points] + [s.imag for s in singular]
    x0, x1, y0, y1 = min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad
    w, h = x1 - x0, y1 - y0
    if h < 0.75 * w:
        c = 0.5 * (y0 + y1)
        y0, y1 = c - 0.375 * w, c + 0.375 * w
    return (x0, x1), (y0, y1)


def hyper_plane(F, path=None, *, x=None, y=None, resolution=72, component="phase", digits=20, samples=10,
                tol=1e-10, threads=None, title=None, hp: HyperPath | None = None):
    """The complex plane of a germ: the principal branch (fast path) with the singular points, the principal
    cuts and a continuation path drawn with its winding word; path segments are colored by the certified ball
    radius at their knots (green: >= ``digits`` digits, amber: >= 60%, red: fewer)."""
    info = _info(F)
    if hp is None:
        hp = hyper_path(F, path, digits=digits, samples=samples)
    if x is None or y is None:
        bx, by = _bounds_for(hp.points, [complex(s) for s in info.singular])
        x = bx if x is None else x
        y = by if y is None else y
    fig = hyper_complex_plot(F, x=x, y=y, resolution=resolution, component=component, tol=tol, threads=threads,
                             title=title if title is not None else info.label)
    spec = fig.spec.to_dict()
    spec["data_context"]["path"] = hp.to_dict()
    from . import Figure
    from .spec import VisualSpec
    fig = Figure(VisualSpec.from_dict(spec))
    return fig.with_primitives(*_path_primitives(hp, digits))


def hyper_path_values(hp: HyperPath, *, title=None, width=760, height=420):
    """Re F, Im F and |F| along the path (dense FP64 curve) with the certified knots, and the unwrapped arg F."""
    from .composition import overlay
    from .scientific import list_line, list_plot
    meta = {"kind": "values along a continuation path", "function": hp.function, "sheet": hp.sheet.describe(),
            "word": [list(w) for w in hp.word], "trust": "curve: FP64 RK4 from certified knots; markers: Arb balls"}
    figs = []
    for i, (name, fn) in enumerate(((r"\Re F", np.real), (r"\Im F", np.imag), (r"\left|F\right|", np.abs))):
        vals = fn(hp.values)
        figs.append(list_line([[float(s), float(v)] if abs(v) < _LIMIT else None for s, v in zip(hp.s, vals)],
                              color=_COLORS[i], label=name, metadata=meta, xlabel=r"s\ (\text{path fraction})",
                              ylabel="F", width=width, height=height))
    figs.append(list_plot([[float(s), float(v.real)] for s, v in zip(hp.knot_s, hp.knot_values)], color="#1d1d1d",
                          marker_size=3, label=r"\text{certified knots (Re)}", metadata=meta))
    values = overlay(*figs, title=title if title is not None else r"F\ \text{along the path}")
    arg = np.unwrap(np.angle(hp.values))
    argf = list_line([[float(s), float(a)] for s, a in zip(hp.s, arg)], color=_COLORS[3],
                     label=r"\arg F\ (\text{continuous})", xlabel=r"s\ (\text{path fraction})", ylabel=r"\arg F",
                     metadata=meta, width=width, height=height, title=r"\arg F\ \text{along the path}")
    return values, argf


def hyper_certainty(hp: HyperPath, *, title=None, width=760, height=360):
    """log10 of the relative ball radius at the knots of the path (the certainty of the transported value)."""
    from .scientific import list_plot
    vals = []
    for s, r in zip(hp.knot_s, hp.knot_relative):
        vals.append([float(s), float(math.log10(r)) if 0 < r < math.inf else (-hp.digits - 5 if r == 0 else None)])
    return list_plot(vals, mode="lollipop", color="#168574", label=r"\log_{10}(\text{radius}/|F|)",
                     xlabel=r"s\ (\text{path fraction})", ylabel=r"\log_{10}\ \text{relative radius}",
                     baseline=-hp.digits, width=width, height=height,
                     title=title if title is not None else r"\text{certainty along the path}",
                     metadata={"kind": "certainty along a continuation path", "digits": hp.digits,
                               "relative_radius": [float(r) for r in hp.knot_relative]})


# ================================================================================================== monodromy

def _recognize(v: complex) -> str:
    """A short LaTeX form of a matrix entry: rationals, rational multiples of pi i, e^(2 pi i p/q), or decimals."""
    def rat(x):
        f = Fraction(x).limit_denominator(12)
        if abs(float(f) - x) <= 1e-9 * max(1.0, abs(x)):
            return f
        return None
    if abs(v) < 1e-12:
        return "0"
    if abs(v.imag) <= 1e-12 * max(1, abs(v)):
        f = rat(v.real)
        if f is not None:
            return str(f.numerator) if f.denominator == 1 else f"\\tfrac{{{f.numerator}}}{{{f.denominator}}}"
    w = v / (1j * math.pi)
    if abs(w.imag) <= 1e-12 * max(1, abs(w)):
        f = rat(w.real)
        if f is not None and f != 0:
            if f.denominator == 1:
                k = {1: "", -1: "-"}.get(f.numerator, str(f.numerator))
            else:
                k = ("-" if f < 0 else "") + f"\\tfrac{{{abs(f.numerator)}}}{{{f.denominator}}}"
            return f"{k}\\pi i"
    if abs(abs(v) - 1) <= 1e-12:      # e^(2 pi i lambda), the eigenvalues of a local monodromy
        f = rat(cmath.phase(v) / (2 * math.pi))
        if f is not None and f != 0:
            return f"e^{{2\\pi i\\cdot {f}}}" if f.denominator > 1 else str(f)
    re_, im_ = f"{v.real:.6g}", f"{abs(v.imag):.6g}"
    if abs(v.imag) < 1e-14 * max(1, abs(v)):
        return re_
    return f"{re_} {'+' if v.imag >= 0 else '-'} {im_}\\,i"


def hyper_monodromy_figure(F, around=None, *, basepoint=None, basis="local", digits=20, title=None):
    """The certified monodromy matrix of F's ODE around a singular point, displayed with the loop: entries as
    midpoints (recognized as rationals / rational multiples of 2 pi i when they are, to 1e-9) with their radii in
    the metadata. ``basis``: "local" (Frobenius basis at the point) or "jets" (at the base point)."""
    from ..hypergeom.continuation import hyper_monodromy
    from . import graphics
    from .scene import line, text
    info = _info(F)
    around = _around_default(info) if around is None else around
    if around is None:
        raise ValueError("F is entire in z: no monodromy around a finite point (give around=0 for the ODE at 0)")
    Mo = hyper_monodromy(info.spec, around=around, basepoint=basepoint, basis=basis, digits=digits)
    M = Mo.matrix
    n = M.rows
    entries = [[M[i, j] for j in range(n)] for i in range(n)]
    prims = []
    cell = 1.0
    for i in range(n):
        for j in range(n):
            cb = entries[i][j]
            v = complex(cb.mid)
            prims.append(text(_recognize(v), [j * cell + 0.5, (n - 1 - i) * cell + 0.5], font_size=16,
                              name="matrix entry",
                              metadata={"kind": "monodromy_entry", "row": i, "col": j, "value": [v.real, v.imag],
                                        "radius": float(cb.radius)}))
    for xb, d in ((-0.1, 0.15), (n * cell + 0.1, -0.15)):
        prims.append(line([[xb + d, -0.05], [xb, -0.05], [xb, n * cell + 0.05], [xb + d, n * cell + 0.05]],
                          stroke="#1d1d1d", width=2, name="bracket", metadata={"kind": "bracket"}))
    bdesc = Mo.basis.describe() if hasattr(Mo.basis, "describe") else str(Mo.basis)
    prims.append(text(r"\text{basis: }" + ("\\text{local Frobenius basis at } z=" + str(around) if basis != "jets"
                                          else "\\text{jets at the base point}"),
                      [n * cell / 2, -0.45], font_size=12, name="basis", metadata={"kind": "label",
                                                                                   "basis": bdesc}))
    fig = graphics(prims, x=(-0.6, n * cell + 0.6), y=(-0.8, n * cell + 0.3),
                   title=title if title is not None else f"\\text{{monodromy around }} z = {around}",
                   xlabel="", ylabel="")
    spec = fig.spec.to_dict()
    spec["axes"] = False
    spec["data_context"] = {"kind": "monodromy matrix", "function": info.label, "around": str(around),
                            "loop": str(Mo.loop), "word": [list(w) for w in Mo.word], "basis": bdesc,
                            "digits": digits, "matrix": [[[complex(e.mid).real, complex(e.mid).imag,
                                                           float(e.radius)] for e in row] for row in entries],
                            "trust": "numerically_enclosed (certified transport)"}
    from . import Figure
    from .spec import VisualSpec
    return Figure(VisualSpec.from_dict(spec))


def _loop_at(info, around, basepoint):
    from ..hypergeom.continuation import ContinuationPath, _need_qqi
    b = _base_point(info) if basepoint is None else _need_qqi(basepoint)
    pa = _need_qqi(around)
    sing = [s for s in info.singular if s != pa]
    rad = None
    if sing and abs(b - pa) >= min(abs(s - pa) for s in sing):
        rad = min(abs(s - pa) for s in sing) / 2
    return b, ContinuationPath.loop(pa, b, radius=rad)


def hyper_sheets(F, around=None, *, basepoint=None, loops=2, digits=20, title=None):
    """The values of F at a base point after k = -loops..loops positive loops around a singular point (certified
    transport along the k-fold lasso): the sheets reached by monodromy, drawn in the value plane."""
    from ..hypergeom.continuation import ContinuationPath, _connect
    from ..hypergeom.germ import hyper_germ
    from .composition import overlay
    from .scientific import list_line, list_plot
    from .scene import text
    info = _info(F)
    around = _around_default(info) if around is None else around
    if around is None:
        raise ValueError("F is entire in z: every loop returns to the same value")
    b, loop = _loop_at(info, around, basepoint)
    g = hyper_germ(info.spec, at=b, digits=digits)
    vals = {}
    for k in range(-loops, loops + 1):
        if k == 0:
            vals[0] = g.jet[0]
            continue
        lp = loop if k > 0 else loop.reversed()
        pts = list(lp.points)
        for _ in range(abs(k) - 1):
            pts = pts + list(lp.points)[1:]
        M = _connect(info.system, ContinuationPath(pts).points, None, None, None, digits)
        vals[k] = _apply(M, list(g.jet))[0]
    ks = sorted(vals)
    pv = [complex(vals[k].mid) for k in ks]
    diffs = [pv[i + 1] - pv[i] for i in range(len(pv) - 1)]
    meta = {"kind": "sheets after loops", "function": info.label, "around": str(around), "basepoint": str(b),
            "loop": str(loop), "values": {str(k): [v.real, v.imag, float(vals[k].radius)] for k, v in zip(ks, pv)},
            "differences": [[d.real, d.imag] for d in diffs],
            "trust": "numerically_enclosed (certified transport along the k-fold loop)"}
    line_ = list_line([[v.real, v.imag] for v in pv], color="#8a8a8a", label=r"\text{loops}", metadata=meta,
                      xlabel=r"\Re F", ylabel=r"\Im F")
    dots = list_plot([[v.real, v.imag] for v in pv], color="#b94d31", marker_size=5,
                     label=r"F\ \text{after}\ k\ \text{loops}", ids=[str(k) for k in ks], metadata=meta)
    fig = overlay(line_, dots, title=title if title is not None else
                  f"F(z_0)\\ \\text{{after }}k\\ \\text{{loops around }} z={around},\\ z_0={b}")
    prims = [text(f"k={k}", _xy(v), offset=(14, -10), font_size=11, name="sheet label",
                  metadata={"kind": "sheet", "loops": k}) for k, v in zip(ks, pv)]
    if diffs and all(abs(d - diffs[0]) <= 1e-8 * max(1, abs(diffs[0])) for d in diffs):
        prims.append(text(r"\Delta = " + _recognize(diffs[0]), _xy(pv[-1]), offset=(0, 28),
                          font_size=13, name="step", metadata={"kind": "constant_step",
                                                                "value": [diffs[0].real, diffs[0].imag]}))
    return fig.with_primitives(*prims)


# ================================================================================================== Riemann sheets

def _slits(b: complex, singular):
    return [(s, (s - b) / abs(s - b)) for s in singular if abs(s - b) > 0]


def _crosses_ray(u, v, s, d):
    """Does the segment u -> v (arrays) cross the ray s + t d (t >= 0)?"""
    def side(p):
        w = p - s
        return d.real * w.imag - d.imag * w.real
    su, sv = side(u), side(v)
    cross = (su * sv) < 0
    with np.errstate(divide="ignore", invalid="ignore"):
        t = su / (su - sv)
    x = u + (v - u) * np.nan_to_num(t)
    w = x - s
    along = d.real * w.real + d.imag * w.imag
    return cross & (along > 0)


def sheet_values(F, Z, sheets=(0, 1, 2), *, around=None, basepoint=None, digits=20, accuracy=48):
    """F on the sheets reached by k loops around ``around`` (k in ``sheets``), over the points Z of the plane slit
    along the rays from the singular points away from the base point b: F_k(z) = e_0 Phi(b -> z) T^k Y_F(b) with
    T the certified jet monodromy at b (midpoints) and Phi the FP64 fundamental matrix along the segment b -> z.
    Returns {k: complex array}. For the principal sheet (k = 0) of 2F1 at b = 1/2 the slit plane is the cut plane."""
    from ..hypergeom.continuation import hyper_monodromy
    from ..hypergeom.germ import hyper_germ
    info = _info(F)
    around = _around_default(info) if around is None else around
    b, loop = _loop_at(info, around if around is not None else 0, basepoint) if around is not None else \
        (_base_point(info), None)
    g = hyper_germ(info.spec, at=b, digits=digits)
    y = np.array([complex(c.mid) for c in g.jet])
    r = len(y)
    if around is not None:
        Mo = hyper_monodromy(info.spec, around=around, basepoint=b, basis="jets", loop=loop, digits=digits)
        T = np.array([[complex(Mo.matrix[i, j].mid) for j in range(r)] for i in range(r)])
    else:
        T = np.eye(r, dtype=complex)
    Phi = _fundamental(_NumODE(info.system), complex(b), Z, [complex(s) for s in info.singular], accuracy)
    out = {}
    for k in sheets:
        Tk = np.linalg.matrix_power(T, k) if k >= 0 else np.linalg.matrix_power(np.linalg.inv(T), -k)
        v = Tk @ y
        out[k] = np.einsum("...j,j->...", Phi[..., 0, :], v)
    return out


def _closed_form(info):
    """An elementary closed form of F that viz.complex_lab can lift (log/power DAG), or None."""
    from ..hypergeom import hyper_simplify
    try:
        e = hyper_simplify(info.spec.head(info.variable))
    except Exception:  # noqa: BLE001
        return None
    if e == info.spec.head(info.variable) or not api.free_symbols(e):
        return None
    return e


def hyper_riemann(F, *, around=None, sheets=3, component="im", x=(-2.0, 3.0), y=(-2.0, 2.0), resolution=33,
                  path=None, basepoint=None, digits=20, method="auto", clip=None, title=None):
    """A Riemann-sheet view of F.

    ``method="lab"``: the complex laboratory of viz.complex_lab with ``riemann=True`` on F's elementary closed
    form (hyper_simplify), with ``path`` (complex points) and ``sheets`` (1-5) -- the existing log/power sheet
    machinery. ``method="transport"``: ``sheets`` sheets F_k (k = 0, 1, ...; loops around ``around``) from
    sheet_values as 3D meshes (height = Re, Im or |F| by ``component``; color = sheet) over the slit plane, with
    the continuation path lifted onto its sheets. ``"auto"``: the laboratory when a closed form exists."""
    info = _info(F)
    if method in ("auto", "lab"):
        e = _closed_form(info)
        if e is not None:
            from .complex_analysis import complex_lab
            pts = None
            if path is not None:
                pts = [complex(p) for p in _as_path(path).points]
                if len(pts) > 1 and pts[0] == pts[-1]:
                    pts = pts[:-1]
                if len(pts) > 32:
                    pts = pts[::math.ceil(len(pts) / 32)]
            try:
                fig = complex_lab(e, variable=info.variable, path=pts, riemann=True,
                                  height_component=component if component in ("re", "im", "abs") else "im",
                                  sheet_count=max(1, min(5, int(sheets))), title=title or info.label,
                                  xrange=tuple(x), yrange=tuple(y))
                spec = fig.spec.to_dict()
                spec["complex_analysis"]["function"]["label"] = info.label
                spec["data_context"] = {"kind": "hypergeometric Riemann sheets", "method": "complex_lab",
                                        "closed_form": api.to_text(e), "function": info.label}
                from . import Figure
                from .spec import VisualSpec
                return Figure(VisualSpec.from_dict(spec))
            except ValueError:
                if method == "lab":
                    raise
        elif method == "lab":
            raise ValueError("no elementary closed form for the complex laboratory: use method='transport'")
    from .three import _node, camera3d, graphics3d
    xr, yr = (float(x[0]), float(x[1])), (float(y[0]), float(y[1]))
    n = int(resolution)
    xs = np.linspace(xr[0], xr[1], n)
    ys = np.linspace(yr[0], yr[1], n)
    Z = xs[None, :] + 1j * ys[:, None]
    around = _around_default(info) if around is None else around
    ks = list(range(int(sheets))) if around is not None else [0]
    vals = sheet_values(F, Z, ks, around=around, basepoint=basepoint, digits=digits)
    b = complex(_base_point(info) if basepoint is None else _qq(basepoint))
    sing = [complex(s) for s in info.singular]
    comp = {"re": np.real, "im": np.imag, "abs": np.abs}[component]
    H = {k: comp(v) for k, v in vals.items()}
    allh = np.concatenate([h[np.isfinite(h)].ravel() for h in H.values()])
    if clip is None:
        lo, hi = np.percentile(allh, [2, 98]) if allh.size else (-1, 1)
        span = max(hi - lo, 1e-6)
        clip = (lo - 0.25 * span, hi + 0.25 * span)
    # faces: the grid triangles that do not straddle a slit or touch a singular point
    idx = np.arange(n * n).reshape(n, n)
    tri = np.concatenate([np.stack([idx[:-1, :-1].ravel(), idx[:-1, 1:].ravel(), idx[1:, 1:].ravel()], 1),
                          np.stack([idx[:-1, :-1].ravel(), idx[1:, 1:].ravel(), idx[1:, :-1].ravel()], 1)])
    Zf = Z.ravel()
    keep = np.ones(len(tri), dtype=bool)
    for s, d in _slits(b, sing):
        for e0, e1 in ((0, 1), (1, 2), (2, 0)):
            keep &= ~_crosses_ray(Zf[tri[:, e0]], Zf[tri[:, e1]], s, d)
    near = np.zeros(n * n, dtype=bool)
    step = max((xr[1] - xr[0]) / (n - 1), (yr[1] - yr[0]) / (n - 1))
    for s in sing:
        near |= np.abs(Zf - s) < 1.2 * step
    nodes = []
    for k in ks:
        h = H[k].ravel()
        bad = near | ~np.isfinite(h) | (h < clip[0]) | (h > clip[1])
        kk = keep & ~bad[tri].any(axis=1)
        used = np.unique(tri[kk])
        remap = -np.ones(n * n, dtype=int)
        remap[used] = np.arange(used.size)
        verts = [[float(Zf[i].real), float(Zf[i].imag), float(h[i])] for i in used]
        faces = remap[tri[kk]].tolist()
        if not faces:
            continue
        nodes.append(_node("mesh", vertices=verts, faces=faces, ids=[str(i) for i in range(len(faces))],
                           color=_COLORS[k % len(_COLORS)], opacity=0.82, name=f"sheet {k}",
                           label=f"\\text{{sheet }}{k}",
                           metadata={"kind": "riemann_sheet", "loops": k, "around": str(around)}))
    hp = None
    if path is not None:
        hp = hyper_path(F, path, digits=min(digits, 20), samples=8)
        hv = comp(hp.values)
        pts3 = [[float(z.real), float(z.imag), float(np.clip(v, *clip))] for z, v in zip(hp.z, hv)]
        nodes.append(_node("line", points=pts3, color="#1d1d1d", width=4, name="lifted path",
                           metadata={"kind": "lifted_path", "word": [list(w) for w in hp.word],
                                     "sheet": hp.sheet.describe()}))
    for s in sing:
        if xr[0] <= s.real <= xr[1] and yr[0] <= s.imag <= yr[1]:
            nodes.append(_node("line", points=[[s.real, s.imag, float(clip[0])], [s.real, s.imag, float(clip[1])]],
                               color="#8a8a8a", width=1, name="singular axis",
                               metadata={"kind": "singular_point", "point": [s.real, s.imag]}))
    if not nodes:
        raise ValueError("no sheet could be drawn in this window")
    fig = graphics3d(nodes, xrange=list(xr), yrange=list(yr), zrange=[float(clip[0]), float(clip[1])],
                     camera=camera3d(zoom=1.2), title=title if title is not None else info.label,
                     xlabel=r"\Re z", ylabel=r"\Im z", zlabel={"re": r"\Re F", "im": r"\Im F",
                                                               "abs": r"|F|"}[component])
    spec = fig.spec.to_dict()
    spec.setdefault("data_context", {})
    spec["data_context"] = {"kind": "hypergeometric Riemann sheets", "method": "transport", "function": info.label,
                            "around": str(around), "sheets": ks, "basepoint": [b.real, b.imag],
                            "component": component, "slits": [[s.real, s.imag, d.real, d.imag]
                                                               for s, d in _slits(b, sing)],
                            "trust": "FP64 transport of the fundamental matrix; certified monodromy (midpoints)"}
    from . import Figure
    from .spec import VisualSpec
    return Figure(VisualSpec.from_dict(spec))


# ================================================================================================== explorer

def hyper_explorer(F, path=None, *, around=None, loops=2, x=None, y=None, resolution=64, digits=20, samples=10,
                   riemann=False, title=None, width=1200):
    """One linked document for a hypergeometric germ: the complex plane (principal branch, singular points, cuts,
    the path with its winding word and certainty coloring), the values along the path (Re/Im/|F|, unwrapped
    arg), the certainty (log10 relative radius), the sheets after loops and the monodromy matrix (when F has a
    branch point), and optionally the Riemann-sheet view."""
    from .composition import grid
    info = _info(F)
    hp = hyper_path(F, path, digits=digits, samples=samples)
    plane = hyper_plane(F, hp=hp, x=x, y=y, resolution=resolution, digits=digits)
    values, argf = hyper_path_values(hp)
    cert = hyper_certainty(hp)
    figs = [plane, values, argf, cert]
    names = ["plane", "values", "argument", "certainty"]
    around = _around_default(info) if around is None else around
    if around is not None:
        figs += [hyper_sheets(F, around, loops=loops, digits=digits),
                 hyper_monodromy_figure(F, around, digits=digits)]
        names += ["sheets", "monodromy"]
    if riemann:
        figs.append(hyper_riemann(F, around=around, path=hp_path_points(hp), digits=digits))
        names.append("riemann")
    return grid(figs, columns=2, names=names, width=width,
                title=title if title is not None else info.label)


def hp_path_points(hp: HyperPath):
    return [_qq(p) for p in hp.points]


# ================================================================================================== Appell F1

def appell_f1_values(a, b1, b2, c, X, Y, *, tol=1e-10, threads=None, max_terms=800):
    """Appell F1(a; b1, b2; c; x, y) on arrays by single sums of fast 2F1 values: sum_m (a)_m (b1)_m /((c)_m m!)
    x^m 2F1(a+m, b2; c+m; y) where |x| <= |y| and |x| < 0.95, the symmetric sum in y where |y| < 0.95 (principal
    branches in the other variable); NaN elsewhere or where a 2F1 value fails. Returns (values, mask_ok)."""
    X = np.asarray(X, dtype=complex)
    Y = np.asarray(Y, dtype=complex)
    X, Y = np.broadcast_arrays(X, Y)
    out = np.full(X.shape, np.nan + 0j)
    ok = np.zeros(X.shape, dtype=bool)
    use_x = (np.abs(X) <= np.abs(Y)) & (np.abs(X) < 0.95)
    use_y = ~use_x & (np.abs(Y) < 0.95)
    for sel, u, v, bu, bv in ((use_x, X, Y, b1, b2), (use_y, Y, X, b2, b1)):
        idx = np.flatnonzero(sel)
        if idx.size == 0:
            continue
        uu, vv = u.ravel()[idx], v.ravel()[idx]
        total = np.zeros(idx.size, dtype=complex)
        good = np.ones(idx.size, dtype=bool)
        active = np.ones(idx.size, dtype=bool)
        quiet = np.zeros(idx.size, dtype=int)
        coef = 1.0 + 0j
        upow = np.ones(idx.size, dtype=complex)
        for m in range(max_terms):
            act = np.flatnonzero(active)
            if act.size == 0:
                break
            r = hyper_fast("2f1", (a + m, bv, c + m), vv[act], tol=tol, threads=threads)
            good[act] &= r.ok
            term = coef * upow[act] * r.values
            total[act] += term
            rel = np.abs(term) / np.maximum(np.abs(total[act]), 1e-300)
            quiet[act] = np.where(rel < 1e-17, quiet[act] + 1, 0)
            active[act[quiet[act] >= 2]] = False
            coef *= (a + m) * (bu + m) / ((c + m) * (m + 1))
            upow = upow * uu
        good &= ~active          # not converged within max_terms
        flat = out.reshape(-1)
        flat[idx] = total
        okf = ok.reshape(-1)
        okf[idx] = good & np.isfinite(total)
    return out, ok


def appell_f1_slice(a, b1, b2, c, *, x=(-1.5, 1.5), y=(-1.5, 1.5), y0=0.5, resolution=41, component="re",
                    complex_x=(-2.0, 3.0), complex_y=(-2.0, 2.0), tol=1e-10, threads=None, title=None, width=1200):
    """Appell F1(a; b1, b2; c; x, y): (1) a real (x, y) slice (``component`` "re", "im" or "abs") with the
    singular locus x y (x-1)(y-1)(x-y) = 0 and the convergence square max(|x|, |y|) < 1; (2) the complex x-plane
    at y = ``y0`` (|y0| < 1, domain coloring) with the singular points x = 0, 1, y0 and the cut x in (1, inf).
    Values by single sums of the fast 2F1 (appell_f1_values); blank where neither sum applies."""
    from .composition import grid
    from .scene import line, point, rectangle, text
    from .scientific import heatmap
    a, b1, b2, c = (complex(v) if not isinstance(v, (int, float)) else float(v) for v in (a, b1, b2, c))
    a, b1, b2, c = complex(a), complex(b1), complex(b2), complex(c)
    xr, yr = (float(x[0]), float(x[1])), (float(y[0]), float(y[1]))
    n = int(resolution)
    xs = xr[0] + (np.arange(n) + 0.5) * (xr[1] - xr[0]) / n
    ys = yr[0] + (np.arange(n) + 0.5) * (yr[1] - yr[0]) / n
    XX, YY = np.meshgrid(xs, ys)
    # points exactly on the locus are left out
    V, ok = appell_f1_values(a, b1, b2, c, XX.astype(complex), YY.astype(complex), tol=tol, threads=threads)
    comp = {"re": np.real, "im": np.imag, "abs": np.abs}[component]
    grid_vals = [[float(comp(v)) if (o and abs(v) < _LIMIT) else None for v, o in zip(vr, orow)]
                 for vr, orow in zip(V, ok)]
    plabel = f"F_1({a.real:g};{b1.real:g},{b2.real:g};{c.real:g};x,y)" if all(
        v.imag == 0 for v in (a, b1, b2, c)) else "F_1(a;b_1,b_2;c;x,y)"
    meta = {"kind": "Appell F1 real slice", "parameters": [[v.real, v.imag] for v in (a, b1, b2, c)],
            "component": component, "evaluated": int(ok.sum()), "points": int(ok.size),
            "method": "single sums of fast 2F1 (x-sum where |x|<=|y|, |x|<0.95; else y-sum where |y|<0.95)",
            "singular_locus": ["x", "y", "x - 1", "y - 1", "x - y"]}
    real_fig = heatmap(grid_vals, x=list(xr), y=list(yr), colors="viridis", label=f"\\{component}\\,F_1"
                       if component != "abs" else r"|F_1|", title=r"\text{real slice: }" + plabel, xlabel="x",
                       ylabel="y", metadata=meta)
    lc = "#1d1d1d"
    prims = []
    for name, pts in (("x = 0", [[0, yr[0]], [0, yr[1]]]), ("y = 0", [[xr[0], 0], [xr[1], 0]]),
                      ("x = 1", [[1, yr[0]], [1, yr[1]]]), ("y = 1", [[xr[0], 1], [xr[1], 1]])):
        if (pts[0][0] == pts[1][0] and xr[0] <= pts[0][0] <= xr[1]) or \
                (pts[0][1] == pts[1][1] and yr[0] <= pts[0][1] <= yr[1]):
            prims.append(line(pts, stroke=lc, width=1.6, dash=(6, 4), name="singular locus",
                              metadata={"kind": "singular_locus", "component": name}))
    lo, hi = max(xr[0], yr[0]), min(xr[1], yr[1])
    if lo < hi:
        prims.append(line([[lo, lo], [hi, hi]], stroke=lc, width=1.6, dash=(6, 4), name="singular locus",
                          metadata={"kind": "singular_locus", "component": "x = y"}))
    prims.append(rectangle([-1, -1], [1, 1], stroke="#ffffff", width=1.4, dash=(2, 3), fill="none",
                           name="convergence region", metadata={"kind": "convergence_region",
                                                                "condition": "max(|x|, |y|) < 1"}))
    prims.append(text(r"x=y", [0.75 * hi, 0.75 * hi], offset=(12, -8), font_size=11, name="locus label",
                      metadata={"kind": "label"}))
    real_fig = real_fig.with_primitives(*prims)
    # complex x-plane at fixed y0
    y0 = complex(y0)
    if abs(y0) >= 0.95:
        raise ValueError("y0 must satisfy |y0| < 0.95 (the y-sum)")
    cxr, cyr = (float(complex_x[0]), float(complex_x[1])), (float(complex_y[0]), float(complex_y[1]))
    _, _, Zc = _grid(cxr, cyr, n)
    Vc, okc = appell_f1_values(a, b1, b2, c, Zc, np.full(Zc.shape, y0), tol=tol, threads=threads)
    meta2 = {"kind": "Appell F1 complex x-plane", "y0": [y0.real, y0.imag], "evaluated": int(okc.sum()),
             "singular_points": [[0, 0], [1, 0], [y0.real, y0.imag]],
             "branch": "principal in x: cut x in (1, inf), continuous from below (y-sum of fast 2F1 values)"}
    cfig = _heat_figure(Vc, okc, cxr, cyr, "phase", title=f"x\\text{{-plane at }} y = {y0.real:g}" +
                        (f"{y0.imag:+g}i" if y0.imag else ""), label=plabel, metadata=meta2, width=760, height=600)
    cp = []
    for s, nm in ((0j, "x = 0"), (1 + 0j, "x = 1"), (y0, "x = y0")):
        if cxr[0] <= s.real <= cxr[1] and cyr[0] <= s.imag <= cyr[1]:
            cp.append(point([s.real, s.imag], size=7, fill="#ffffff", stroke="#1d1d1d", width=2,
                            name="singular point", metadata={"kind": "singular_point", "point": nm}))
            cp.append(text(nm, [s.real, s.imag], offset=(0, 16), font_size=12, math=False, name="singular label",
                           metadata={"kind": "label"}))
    seg = _clip_ray(1 + 0j, 1 + 0j, cxr, cyr)
    if seg is not None:
        cp.append(line([[seg[0].real, 0], [seg[1].real, 0]], stroke=_CUT, width=2.5, dash=(7, 4), name="branch cut",
                       metadata={"kind": "branch_cut", "start": [1, 0], "direction": [1, 0]}))
    cfig = cfig.with_primitives(*cp)
    return grid([real_fig, cfig], columns=2, names=["real slice", "complex x-plane"], width=width,
                title=title if title is not None else r"\text{Appell }" + plabel)

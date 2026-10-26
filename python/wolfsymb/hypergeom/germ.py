"""Germs of hypergeometric functions: a value is a germ, and its sheet is the homotopy class of its path (HG-09).

A ``Germ`` is (system, point, jet, path class): the hypergeometric ODE of F, the point z, the certified jet
(F, F', ..., F^(r-1)) there, and the path from the function's root along which F was continued. The root of a
pFq (p <= q + 1) is the analytic germ at z = 0 (the series, i.e. the exponent-0 element of the Frobenius basis
there); the root of U(a, b, z) is its principal germ at z = 1 (Arb's value).

- ``hyper_germ(F, at=z0)`` is the principal germ at z0: continued along the principal path (the segment from
  the root, passing below z = 1 for real z0 > 1 — Mathematica's convention "continuous from below" on the cut).
- ``hyper_continue(germ_or_F, path)`` continues along an exact ContinuationPath and records the path: the
  returned germ's ``sheet`` is (endpoint, reduced word of loops around the singular points), so germs at the same
  point with non-homotopic paths compare unequal even when their values happen to agree.

Values are recomputed from the root along the whole path at the requested precision (certified Taylor/Frobenius
transport, cpp/holonomic), so chained continuations do not lose accuracy.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction

from .. import api
from .. import _core
from ..errors import BranchRequired, NoCertifiedMethod, ParameterPole, UnsupportedDomainError
from .continuation import (CBall, ContinuationPath, HyperSpec, Infinity, LocalBasis, QQi, _as_expr, _connect,
                           _int_value, _is0, _need_qqi, hyper_spec, hyper_system, path_word)

__all__ = ["Germ", "Sheet", "hyper_germ", "hyper_continue"]


@dataclass(frozen=True)
class Sheet:
    """The sheet of a germ: its point and the reduced word (loops around the singular points, in order) of the
    path from the root. ``principal`` says whether the word is that of the principal path to the point."""

    point: QQi
    word: tuple
    principal: bool = field(default=False, compare=False)
    singular: tuple = field(default=(), compare=False)

    def describe(self) -> str:
        if not self.word:
            w = "trivial word"
        else:
            def g(idx, e):
                s = self.singular[idx] if idx < len(self.singular) else idx
                return f"g[{s}]" + ("" if e == 1 else "^-1")
            w = " ".join(g(i, e) for i, e in self.word)
        return f"z = {self.point}, {w}" + (" (principal)" if self.principal else "")

    def __repr__(self):
        return f"Sheet({self.describe()})"


def _principal_path(spec: HyperSpec, z: QQi) -> ContinuationPath:
    """The principal path from the root to z (Mathematica's principal branch)."""
    if spec.kind == "u":
        base = QQi(1)
        if z.im == 0 and z.re <= 0:
            if z.re == 0:
                raise UnsupportedDomainError("U(a, b, z) at z = 0 is a singular point")
            return ContinuationPath([base, QQi(0, 1), z])     # continuous from above on the cut z < 0
        return ContinuationPath([base, z]) if z != base else ContinuationPath([base])
    if z == QQi(0):
        return ContinuationPath([QQi(0)])
    if spec.p == spec.q + 1 and z.im == 0 and z.re >= 1:
        if z.re == 1:
            raise UnsupportedDomainError("z = 1 is a singular point of the equation: use hyper_asymptotic(..., "
                                         "limit=1) or hyper_eval for the value there")
        return ContinuationPath([QQi(0), QQi(1, Fraction(-1, 2)), z])   # continuous from below on the cut
    return ContinuationPath([QQi(0), z])


class Germ:
    """A certified germ of a hypergeometric function: point, jet, sheet, path.

    Attributes: ``spec`` (the function without its argument), ``system`` (its ODE), ``point``, ``jet`` (CBalls
    F, F', ..., F^(r-1)), ``value`` (= jet[0]), ``path`` (from the root), ``sheet``, ``digits``, ``trust``
    ("numerically_enclosed"), ``trace`` (how it was computed). Two germs are equal iff they belong to the same
    function, sit at the same point and have the same sheet (path class); values are not compared.
    """

    def __init__(self, spec, system, path: ContinuationPath, jet: list, digits: int, info: dict):
        self.spec = spec
        self.system = system
        self.path = path
        self.point = path.end
        self.jet = jet
        self.digits = digits
        self.info = info
        self.trust = "numerically_enclosed"
        sing = tuple(_need_qqi(s) for s in system.singular_points())
        root = QQi(0) if spec.kind == "pfq" else None
        w = path_word(path.points, sing, root=root)
        pw = path_word(_principal_path(spec, self.point).points, sing, root=root)
        self.sheet = Sheet(self.point, w, principal=(w == pw), singular=sing)

    @property
    def value(self) -> CBall:
        return self.jet[0]

    def derivative(self, k: int = 1) -> CBall:
        return self.jet[k]

    @property
    def local_basis(self) -> str:
        return f"jets (F, ..., F^({len(self.jet) - 1})) at z = {self.point}"

    @property
    def trace(self) -> dict:
        return dict(self.info)

    def continue_along(self, path, digits: int | None = None) -> "Germ":
        return hyper_continue(self, path, digits=digits)

    def at_digits(self, digits: int) -> "Germ":
        """The same germ recomputed with another precision."""
        return _germ_along(self.spec, self.path, digits)

    def __eq__(self, other):
        return (isinstance(other, Germ) and self.spec.key() == other.spec.key() and self.point == other.point
                and self.sheet == other.sheet)

    def __hash__(self):
        return hash((self.spec.key(), self.point, self.sheet))

    def as_result(self):
        """The value as a HyperResult (trust, plan with explain(), path, sheet)."""
        from .numeric import EvalPlan, HyperResult
        plan = EvalPlan(steps=list(self.info.get("steps", [])), precision_digits=self.digits)
        return HyperResult(value=self.value.ball(), trust=self.trust, plan=plan, digits=self.digits,
                           sheet=self.sheet.describe(), path=self.path)

    def explain(self) -> str:
        return "\n".join(f"{i + 1}. {s}" for i, s in enumerate(self.info.get("steps", [])))

    def __repr__(self):
        return f"Germ({self.spec.name()} at z = {self.point}, value {self.value}, {self.sheet.describe()})"


def _root_data(spec: HyperSpec, system, digits: int, at=None):
    """(basis or None, right-hand column) for the root of the function (U: Arb's principal jet at ``at``)."""
    if spec.kind == "u":
        pt = api.number(1) if at is None else at.expr()
        jet = _core.holo_arb_jet("u", [spec.a[0], spec.b[0]], 0, pt, system.order, digits + 10, False)
        return None, [[d] for d in jet]
    B0 = system.local_basis(0)
    idx = system.analytic_index(B0)
    scale = api.number(1)
    if spec.regularized:
        for bj in spec.b:
            n = _int_value(bj)
            if n is not None and n <= 0:
                raise NoCertifiedMethod("regularized pFq with a nonpositive integer lower parameter: the germ is not "
                                        "the exponent-0 series (use hyper_parameter_limit)")
            scale = scale / api.gamma(_as_expr(bj))
    else:
        for bj in spec.b:
            n = _int_value(bj)
            if n is not None and n <= 0:
                raise ParameterPole(f"pFq has a pole at the lower parameter {bj}")
    col = [[scale if i == idx else api.number(0)] for i in range(system.order)]
    return B0, col


def _germ_along(spec: HyperSpec, path: ContinuationPath, digits: int) -> Germ:
    system = hyper_system(spec)
    if any(isinstance(p, Infinity) for p in path.points):
        raise UnsupportedDomainError("a germ path cannot pass through infinity")
    pts = list(path.points)
    # refuse paths through singular points before any numerics (path_word raises)
    path_word(pts, system.singular_points(), root=QQi(0) if spec.kind == "pfq" else None)
    if spec.kind == "u" and path == _principal_path(spec, path.end):
        # the principal germ of U is Arb's value at the point itself (the recessive solution at large |z| is
        # ill-conditioned for transport); the path still records the sheet
        B0, col = _root_data(spec, system, digits, at=path.end)
        info = dict(prec=0, terms=0, taylor_steps=0,
                    steps=[f"principal U at z = {path.end} by Arb (acb_hypgeom_u), jet of order {system.order}"])
        jet = [CBall.from_dump(d[0]) for d in col]
        return Germ(spec, system, path, jet, digits, info)
    B0, col = _root_data(spec, system, digits)
    steps = []
    if B0 is not None:
        if pts[0] != QQi(0):
            raise UnsupportedDomainError("internal: pFq paths start at the root 0")
        if len(pts) == 1:   # the root itself: F^(k)(0) = k! (series coefficient), by Arb at z = 0
            from .continuation import arb_jet
            jet = arb_jet(spec, 0, system.order, digits)
            info = dict(prec=0, terms=0, taylor_steps=0, steps=["the root: the series at z = 0"])
            return Germ(spec, system, path, jet, digits, info)
        e = B0.eval_point(pts[1])
        run = [e] + (pts[1:] if pts[1] != e else pts[2:])
        steps.append(f"root: the series at 0 = the exponent-0 element of the Frobenius basis at 0 "
                     f"({B0.describe()}), evaluated at z = {e} with a certified tail bound")
    else:
        run = pts
        steps.append(f"root: principal U at z = {pts[0]} by Arb (acb_hypgeom_u), jet of order {system.order}")
    if len(run) > 1:
        steps.append(f"certified Taylor transport of the jet along {' -> '.join(map(str, run))} "
                     "(coefficient recurrence, majorant tail bounds, steps inside the disks of convergence)")
    M = _connect(system, run, B0, None, col, digits)
    jet = [M[i, 0] for i in range(system.order)]
    steps.append(f"working precision {M.info.get('prec')} bits, {M.info.get('steps')} Taylor steps, up to "
                 f"{M.info.get('terms')} terms; {digits} digits requested")
    info = dict(M.info)
    info["taylor_steps"] = info.pop("steps", 0)
    info["steps"] = steps
    return Germ(spec, system, path, jet, digits, info)


def hyper_germ(F, at=None, path=None, branch: str = "principal", digits: int = 30) -> Germ:
    """The germ of a hypergeometric function at a point (HGE-1 §8.3, §12.4).

    ``F``: a head (hypergeometric2F1(a, b, c, z), ..., hypergeometricU) with numeric parameters, or a HyperSpec /
    (a_list, b_list). ``at``: the exact point (default: F's own argument when it is a number). ``branch=
    "principal"``: the principal value (continuous from below on the cut of q+1Fq, from above for U). ``path``:
    continue the principal germ at path.start along it (same as hyper_continue). The jet entries are certified
    balls (trust "numerically_enclosed").
    """
    spec = hyper_spec(F)
    if path is not None:
        path = path if isinstance(path, ContinuationPath) else ContinuationPath(path)
        g0 = hyper_germ(spec, at=path.start, digits=digits)
        return hyper_continue(g0, path, digits=digits)
    if branch != "principal":
        raise BranchRequired("only the principal branch has a default path; give path= for other sheets")
    if at is None:
        at = spec.z
    if at is None:
        raise UnsupportedDomainError("give the point: hyper_germ(F, at=z0)")
    z = _need_qqi(at)
    return _germ_along(spec, _principal_path(spec, z), digits)


def hyper_continue(germ_or_F, path, digits: int | None = None, precision_bits: int | None = None) -> Germ:
    """Continue a germ (or the principal germ of F at path.start) along an exact path; the result's sheet records
    the path class. ``path``: a ContinuationPath (or a list of points) starting at the germ's point."""
    path = path if isinstance(path, ContinuationPath) else ContinuationPath(path)
    if precision_bits is not None and digits is None:
        digits = max(5, int(precision_bits / 3.3219280948873623))
    if isinstance(germ_or_F, Germ):
        g = germ_or_F
        if path.start != g.point:
            raise UnsupportedDomainError(f"the path starts at {path.start}, the germ is at {g.point}")
        full = g.path + path
        return _germ_along(g.spec, full, digits if digits is not None else g.digits)
    spec = hyper_spec(germ_or_F)
    d = digits if digits is not None else 30
    g0 = hyper_germ(spec, at=path.start, digits=d)
    return hyper_continue(g0, path, digits=d)

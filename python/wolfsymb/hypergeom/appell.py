"""The Appell heads appellF1..appellF4 (Mathematica AppellF1..AppellF4) in the engine: the bridge between the C++
heads and the HG5 multivariate layer (horn.py, multi.py).

- ``appell_series(head)``: the HornSeries (Appell family with the head's parameters) and the point (x, y);
- ``numeric_hook``: installed in the C++ evaluator (api.py); outside the region of the double series the heads'
  ``evaluate(..., backend="arb")`` calls it: the certified Pfaffian continuation of HG5 along the radial path (the
  principal sheet: the Mittag-Leffler star of the origin; BranchRequired when the radial path meets the singular
  locus, i.e. on a cut);
- ``reduce_head`` / ``simplify_appell``: exact reductions to 2F1 used by hyper_simplify (each identity holds on the
  whole principal sheet where it is applied, see ``RULES``);
- ``plan_appell``: the planner's representation graph for an Appell head (special case, double series, Pfaffian
  transport, mpmath), with explain().

Branch conventions: the principal value is the radial continuation (HG5). It agrees with Mathematica's AppellF1,
AppellF2, AppellF4 off their cuts and with AppellF3 on the real plane; off the real axis Mathematica's AppellF3 can be
on another sheet (Bezuglov et al. 2026, eq. 6.38: at (2 - i, 3 + i) Mathematica's value is the radial one continued
once more around y = 1). On the cuts (the radial path through the singular locus) the head raises BranchRequired;
``hyper_eval(..., path=...)`` / ``multi_eval(H, point, path=...)`` fix a side.

Points on singular components not through the origin (F1/F2/F3 on x = 1, y = 1, F2 on x + y = 1, F4 on the conic):
the limit of the principal value (rules ``appell_f1_unit``, ``appell_f3_unit``; otherwise the certified limit of
hypergeom/locus.py), finite when the other local exponents have positive real part. ``convention="mathematica"``
(plan_appell, hyper_eval): Mathematica's AppellF3 where its rule is known (|x| < 1: principal; real x > 1, y > 0:
the F3 -> F2 formula ``appell_f3_mathematica``), NoCertifiedMethod elsewhere.
"""

from __future__ import annotations

import math
from fractions import Fraction

from .. import api
from ..api import Expr, number
from ..errors import BranchRequired, NoCertifiedMethod, ParameterPole, UnsupportedDomainError

__all__ = ["APPELL_HEADS", "RULES", "describe_appell", "appell_series", "numeric_hook", "reduce_head",
           "simplify_appell", "plan_appell", "is_appell", "appell_f3_mathematica", "CONVENTIONS"]

# head name -> (kind, number of parameters, Horn family constructor name)
APPELL_HEADS = {"appellF1": (1, 4, "appell_f1"), "appellF2": (2, 5, "appell_f2"), "appellF3": (3, 5, "appell_f3"),
                "appellF4": (4, 4, "appell_f4")}
_BY_KIND = {v[0]: k for k, v in APPELL_HEADS.items()}

RULES = {
    "appell_axis": "F(x, 0) and F(0, y) are 2F1 (F1: 2F1(a, b1; c; x), 2F1(a, b2; c; y); F2: 2F1(a, b1; c1; x), "
                   "2F1(a, b2; c2; y); F3: 2F1(a1, b1; c; x), 2F1(a2, b2; c; y); F4: 2F1(a, b; c1; x), 2F1(a, b; c2; y))",
    "appell_zero_parameter": "a vanishing upper parameter removes one summation index (F1: b2 = 0 -> 2F1(a, b1; c; x); "
                             "F2: b2 = 0 -> 2F1(a, b1; c1; x); F3: a2 or b2 = 0 -> 2F1(a1, b1; c; x))",
    "appell_f1_diagonal": "F1(a; b1, b2; c; x, x) = 2F1(a, b1 + b2; c; x) (DLMF 16.16.1 at y = x)",
    "appell_f1_a_eq_c": "F1(a; b1, b2; a; x, y) = (1 - x)^(-b1) (1 - y)^(-b2) (product of the binomial series)",
    "appell_f2_b_eq_c": "F2(a; b1, b2; b1, c2; x, y) = (1 - x)^(-a) 2F1(a, b2; c2; y/(1 - x)) (and symmetrically); "
                        "y/(1 - x) avoids [1, oo) on F2's principal sheet",
    "appell_f1_unit": "F1(a; b1, b2; c; 1, y) = Gamma(c) Gamma(c - a - b1)/(Gamma(c - a) Gamma(c - b1)) 2F1(a, b2; c - b1; y) "
                      "if Re(c - a - b1) > 0 (and symmetrically at y = 1): the limit of the principal value on the "
                      "component x = 1 (Gauss's sum termwise; checked against the certified limit, locus.py)",
    "appell_f3_unit": "F3(a1, a2, b1, b2; c; 1, y) = Gamma(c) Gamma(c - a1 - b1)/(Gamma(c - a1) Gamma(c - b1)) "
                      "3F2(a2, b2, c - a1 - b1; c - a1, c - b1; y) if Re(c - a1 - b1) > 0 (at y = 1 also "
                      "Re(c - a2 - b2) > 0; symmetrically at y = 1): Gauss's sum termwise in "
                      "F3 = sum_n (a2)_n (b2)_n/((c)_n n!) y^n 2F1(a1, b1; c + n; x)",
    "mathematica_f3_f2": "Mathematica's AppellF3 for real x > 1, y > 0: F3 = sum over (al, be) in {(a1, b1), (b1, a1)}, "
                         "(al', be') in {(a2, b2), (b2, a2)} of Gamma(c) Gamma(be - al) Gamma(be' - al')/(Gamma(be) "
                         "Gamma(be') Gamma(c - al - al')) (-x)^(-al) (-y)^(-al') F2(1 + al + al' - c; al, al'; 1 + al - "
                         "be, 1 + al' - be'; 1/x, 1/y), principal powers and F2 values (convention='mathematica')",
    "appell_f4_bailey": "Bailey: F4(a, b; c, a + b - c + 1; X(1 - Y), Y(1 - X)) = 2F1(a, b; c; X) 2F1(a, b; a + b - c + 1; "
                        "Y), X, Y = (1 +- (x - y) - sqrt((1 - x - y)^2 - 4 x y))/2 (DLMF 16.16.6); applied for real "
                        "rational x, y on the principal sheet (the discriminant stays positive on the radial path)",
}


def is_appell(e) -> bool:
    return isinstance(e, Expr) and e.kind == "call" and getattr(e.head, "name", "") in APPELL_HEADS and \
        not e.head.orders


def describe_appell(e):
    """(kind, parameters [Expr], x, y) of an Appell call, or None."""
    if not is_appell(e):
        return None
    kind, npar, _ = APPELL_HEADS[e.head.name]
    args = list(e.args)
    if len(args) != npar + 2:
        return None
    return kind, args[:npar], args[npar], args[npar + 1]


def _head(kind, params, x, y):
    return getattr(api, _BY_KIND[kind])(*params, x, y)


# ============================================================================================== HG5 bridge


def appell_series(e, values_only: bool = True):
    """(HornSeries with the head's parameter values, point (x, y) as exact Gaussian rationals or None)."""
    from . import horn
    from .continuation import qqi
    d = describe_appell(e)
    if d is None:
        raise UnsupportedDomainError(f"not an Appell head: {api.to_text(e)}")
    kind, params, x, y = d
    fam = getattr(horn, APPELL_HEADS[e.head.name][2])
    H = fam(*params)
    pt = (qqi(x), qqi(y))
    return H, (None if pt[0] is None or pt[1] is None else pt)


def _check_lower(kind, params):
    """ParameterPole at a non-positive integer lower parameter (the double series is undefined)."""
    lows = {1: [3], 2: [3, 4], 3: [4], 4: [2, 3]}[kind]
    for i in lows:
        b = params[i]
        if b.kind == "number":
            try:
                v = Fraction(b.to_python())
            except (TypeError, ValueError):
                continue
            if v.denominator == 1 and v <= 0:
                raise ParameterPole(f"Appell F{kind}: the lower parameter {api.to_text(b)} is a non-positive integer "
                                    "(the double series is undefined)")


_HOOK_CACHE: dict = {}


def numeric_hook(kind: int, args, digits: int) -> str:
    """The C++ evaluator's hook: the certified value of an Appell head with exact arguments as a ball dump (multi_eval
    on the principal sheet). Raises the engine's typed errors."""
    from .multi import multi_eval
    name = _BY_KIND[kind]
    key = (name, tuple(api.to_text(a) for a in args), int(digits))
    hit = _HOOK_CACHE.get(key)
    if hit is not None:
        return hit
    e = _head(kind, args[:-2], args[-2], args[-1])
    if not is_appell(e):     # folded (L0)
        return _ball_dump(api.evaluate(e, backend="arb", digits=digits))
    _check_lower(kind, list(e.args)[:-2])
    red = reduce_head(e)
    if red is not None:      # an exact 2F1 form (the axes x = 0, y = 0 are singular lines of the Pfaffian system)
        try:
            dump = _ball_dump(api.evaluate(red[0], backend="arb", digits=int(digits)))
        except NoCertifiedMethod:        # e.g. 3F2 beyond the unit disk (F3 on x = 1): the planner continues it
            from .numeric import hyper_eval
            dump = _result_cball(hyper_eval(red[0], digits=int(digits))).dump
        _HOOK_CACHE[key] = dump
        return dump
    H, pt = appell_series(e)
    if pt is None:
        raise NoCertifiedMethod("the Appell continuation needs exact (Gaussian) rational x and y")
    r = principal_value(H, pt, int(digits))
    dump = r.ball.dump
    if len(_HOOK_CACHE) > 512:
        _HOOK_CACHE.clear()
    _HOOK_CACHE[key] = dump
    return dump


def below_path(H, pt) -> list:
    """The path of the value on a cut at a real point: from the series start point s (x, y) straight to
    (x - i d, y - i d) and up to (x, y) (the limit from Im x, Im y -> 0-, Mathematica's convention for AppellF1 and
    Hypergeometric2F1)."""
    from .continuation import QQi
    from .multi import _series_radius, _start_scale, _values
    vals = _values(H)
    s = _start_scale(pt, _series_radius(H, vals))
    start = tuple(c * s for c in pt)
    scale = max(Fraction(1), *(abs(c.re) for c in pt))
    dd = scale / 64
    low = tuple(QQi(c.re, c.im - dd) for c in pt)
    return [start, low, tuple(pt)]


def principal_value(H, pt, digits: int):
    """multi_eval on the principal sheet; at a real point on a cut (the radial path meets the singular locus) the
    limit from below (``below_path``), as Mathematica. Non-real points on a cut raise BranchRequired."""
    from .multi import multi_eval
    try:
        return multi_eval(H, pt, digits=digits)
    except BranchRequired:
        if any(c.im != 0 for c in pt):
            raise
        r = multi_eval(H, pt, digits=digits, path=below_path(H, pt))
        r.sheet = "below the cut (limit Im x, Im y -> 0-)"
        r.germ.trace.append("on a cut: the limit from below (Im x, Im y -> 0-), as Mathematica")
        return r


def _result_cball(r):
    """The exact CBall of a HyperResult (its enclosure, or its Ball widened by the printed digits)."""
    from .planner import ball_to_cball
    cb = r._cball()
    return cb if cb is not None else ball_to_cball(r.value)


def _ball_dump(b) -> str:
    from .planner import ball_to_cball
    return ball_to_cball(b).dump


# ============================================================================================== reductions


def _num_fraction(e):
    if isinstance(e, Expr) and e.kind == "number":
        try:
            v = e.to_python()
        except TypeError:
            return None
        if isinstance(v, (int, Fraction)):
            return Fraction(v)
    return None


def _zero(e) -> bool:
    return isinstance(e, Expr) and e.kind == "number" and e == 0


def _one(e) -> bool:
    return isinstance(e, Expr) and e.kind == "number" and e == 1


def _re_pos(e):
    """True when e is an exact Gaussian rational with positive real part (decided exactly), else False."""
    from .continuation import qqi
    q = qqi(api.expand(e)) if isinstance(e, Expr) else qqi(e)
    return q is not None and q.re > 0


def _not_npi(e) -> bool:
    """e is an exact number that is not a non-positive integer (so Gamma(e) is finite)."""
    from .continuation import qqi
    q = qqi(api.expand(e))
    return q is not None and not (q.im == 0 and q.re.denominator == 1 and q.re <= 0)


def reduce_head(e):
    """(closed form, [rule names]) for one Appell head, or None. Only identities valid on the whole principal sheet
    where they are applied (RULES)."""
    d = describe_appell(e)
    if d is None:
        return None
    kind, p, x, y = d
    F21 = api.hypergeometric2F1
    if kind == 1:
        a, b1, b2, c = p
        if _zero(y) or _zero(b2):
            return F21(a, b1, c, x), ["appell_axis" if _zero(y) else "appell_zero_parameter"]
        if _zero(x) or _zero(b1):
            return F21(a, b2, c, y), ["appell_axis" if _zero(x) else "appell_zero_parameter"]
        if api.expand(x - y) == 0:
            return F21(a, b1 + b2, c, x), ["appell_f1_diagonal"]
        if api.expand(a - c) == 0:
            return (1 - x) ** (-b1) * (1 - y) ** (-b2), ["appell_f1_a_eq_c"]
        for xx, yy, bb1, bb2 in ((x, y, b1, b2), (y, x, b2, b1)):
            if _one(xx) and _re_pos(c - a - bb1) and _not_npi(c - a) and _not_npi(c - bb1):
                G = api.gamma
                return (G(c) * G(c - a - bb1) / (G(c - a) * G(c - bb1)) * F21(a, bb2, c - bb1, yy),
                        ["appell_f1_unit"])
        return None
    if kind == 2:
        a, b1, b2, c1, c2 = p
        if _zero(y) or _zero(b2):
            return F21(a, b1, c1, x), ["appell_axis" if _zero(y) else "appell_zero_parameter"]
        if _zero(x) or _zero(b1):
            return F21(a, b2, c2, y), ["appell_axis" if _zero(x) else "appell_zero_parameter"]
        if api.expand(b1 - c1) == 0:
            return (1 - x) ** (-a) * F21(a, b2, c2, y / (1 - x)), ["appell_f2_b_eq_c"]
        if api.expand(b2 - c2) == 0:
            return (1 - y) ** (-a) * F21(a, b1, c1, x / (1 - y)), ["appell_f2_b_eq_c"]
        return None
    if kind == 3:
        a1, a2, b1, b2, c = p
        if _zero(y) or _zero(a2) or _zero(b2):
            return F21(a1, b1, c, x), ["appell_axis" if _zero(y) else "appell_zero_parameter"]
        if _zero(x) or _zero(a1) or _zero(b1):
            return F21(a2, b2, c, y), ["appell_axis" if _zero(x) else "appell_zero_parameter"]
        for xx, yy, p1, q1, p2, q2 in ((x, y, a1, b1, a2, b2), (y, x, a2, b2, a1, b1)):
            if _one(xx) and _re_pos(c - p1 - q1) and _not_npi(c - p1) and _not_npi(c - q1) and \
                    (not _one(yy) or _re_pos(c - p2 - q2)):
                G = api.gamma
                return (G(c) * G(c - p1 - q1) / (G(c - p1) * G(c - q1)) *
                        api.hypergeometricPFQ([p2, q2, c - p1 - q1], [c - p1, c - q1], yy), ["appell_f3_unit"])
        return None
    a, b, c1, c2 = p
    if _zero(y):
        return F21(a, b, c1, x), ["appell_axis"]
    if _zero(x):
        return F21(a, b, c2, y), ["appell_axis"]
    if api.expand(c1 + c2 - (a + b + 1)) == 0:
        r = _bailey(a, b, c1, c2, x, y)
        if r is not None:
            return r, ["appell_f4_bailey"]
    return None


def _bailey(a, b, c1, c2, x, y):
    xf, yf = _num_fraction(x), _num_fraction(y)
    if xf is None or yf is None:
        return None
    # the radial path must stay on the principal sheet: for x, y >= 0 sqrt(x) + sqrt(y) < 1 (decided exactly)
    if xf >= 0 and yf >= 0 and not (1 - xf - yf > 0 and (1 - xf - yf) ** 2 > 4 * xf * yf):
        return None
    if (xf >= 1 and yf >= 0) or (yf >= 1 and xf >= 0):
        return None
    disc = (1 - x - y) ** 2 - 4 * x * y
    s = api.sqrt(api.expand(disc))
    X = (1 + x - y - s) / 2
    Y = (1 - x + y - s) / 2
    F21 = api.hypergeometric2F1          # c1 + c2 = a + b + 1 (the condition is symmetric in c1, c2)
    return F21(a, b, c1, X) * F21(a, b, c2, Y)


CONVENTIONS = ("principal", "mathematica")


def appell_f3_mathematica(a1, a2, b1, b2, c, x, y) -> Expr:
    """The four-term F3 -> F2 connection formula that Mathematica's AppellF3 applies outside the unit bidisk (seen with
    Trace in Mathematica 15.0): sum of Gamma(c) Gamma(be - al) Gamma(be' - al')/(Gamma(be) Gamma(be') Gamma(c - al -
    al')) (-x)^(-al) (-y)^(-al') F2(1 + al + al' - c; al, al'; 1 + al - be, 1 + al' - be'; 1/x, 1/y) over
    al in {a1, b1}, al' in {a2, b2} (be, be' the other parameter of each pair). Raises NoCertifiedMethod when a1 - b1
    or a2 - b2 is an integer (the Gamma factors are singular: a limit would be needed)."""
    from .continuation import qqi
    a1, a2, b1, b2, c, x, y = (api._as_expr(v) for v in (a1, a2, b1, b2, c, x, y))
    for d in (a1 - b1, a2 - b2):
        q = qqi(api.expand(d))
        if q is not None and q.im == 0 and q.re.denominator == 1:
            raise NoCertifiedMethod("the F3 -> F2 formula is singular when a1 - b1 or a2 - b2 is an integer")
    G = api.gamma
    tot = number(0)
    for al, be in ((a1, b1), (b1, a1)):
        for ap, bp in ((a2, b2), (b2, a2)):
            coef = G(c) * G(be - al) * G(bp - ap) / (G(be) * G(bp) * G(c - al - ap))
            tot = tot + coef * (-x) ** (-al) * (-y) ** (-ap) * api.appellF2(1 + al + ap - c, al, ap, 1 + al - be,
                                                                              1 + ap - bp, 1 / x, 1 / y)
    return tot


def _mathematica_f3_region(x, y) -> str:
    """'principal' (Mathematica's AppellF3 agrees with the principal value: |x| < 1), 'formula' (real x > 1, y > 0:
    the F3 -> F2 formula) or 'unknown' (Mathematica's numerical AppellF1Dump scheme, no consistent sheet)."""
    from .continuation import qqi
    qx, qy = qqi(x), qqi(y)
    if qx is None or qy is None:
        return "unknown"
    if qx.abs2() < 1:
        return "principal"
    if qx.im == 0 and qy.im == 0 and qx.re > 1 and qy.re > 0:
        return "formula"
    return "unknown"


def simplify_appell(expr, explain: bool = False):
    """Every Appell head of ``expr`` with an applicable reduction replaced (bottom-up)."""
    expr = api._as_expr(expr)
    memo, log = {}, []

    def walk(e):
        if e in memo:
            return memo[e]
        args = list(e.args) if e.kind in ("call", "add", "mul", "pow") else []
        out = e
        if args:
            new = [walk(a) for a in args]
            if any(not (u == v) for u, v in zip(new, args)):
                out = api.rebuild(e, new)
        r = reduce_head(out) if out.kind == "call" else None
        if r is not None:
            log.append((api.to_text(out), r[1]))
            out = r[0]
        memo[e] = out
        return out

    out = walk(expr)
    return (out, log) if explain else out


# ============================================================================================== planner


def _series_ratio(kind, x: complex, y: complex) -> float:
    G = {1: 1, 2: 2, 3: 1, 4: 4}[kind]
    return G * max(abs(x), abs(y))


def _cx(e) -> complex:
    from .continuation import qqi
    q = qqi(e)
    if q is not None:
        return complex(q)
    return complex(api.evaluate(e, backend="arb", digits=20))


def plan_appell(e, digits: int = 30, method: str = "auto", goal: str = "certified", allow=None,
                certified: bool = True, path=None, convention: str = "principal"):
    """The plan of an Appell head with numerical arguments (see hypergeom.planner): candidates ``special_case`` (a
    reduction to 2F1, RULES), ``appell_series`` (the double series in C++ with a certified tail bound, near the
    origin), ``pfaffian_transport`` (HG5: the series at a scaled point, then certified Pfaffian transport along the
    radial path or the given path), ``mpmath`` (heuristic).

    ``convention``: "principal" (default: the radial continuation, limit from below on cuts) or "mathematica":
    Mathematica's AppellF3 where its rule is known - |x| < 1: the principal value; real x > 1, y > 0: the F3 -> F2
    connection formula Mathematica applies (appell_f3_mathematica, reproduced to >= 22 digits at 32 points);
    elsewhere NoCertifiedMethod (Mathematica's numerical scheme there is not on a consistent sheet; see
    docs_external/hypergeometric.md). For F1, F2, F4 Mathematica's convention is the principal one."""
    from .planner import Candidate, Plan, PlanNode, ENCLOSED, _canon, _fmt_cost
    if convention not in CONVENTIONS:
        raise ValueError(f"convention must be one of {CONVENTIONS}")
    d = describe_appell(e)
    kind, params, x, y = d
    if convention == "mathematica" and kind == 3 and path is None:
        region = _mathematica_f3_region(x, y)
        if region == "unknown":
            raise NoCertifiedMethod(
                f"convention='mathematica': at ({api.to_text(x)}, {api.to_text(y)}) Mathematica's AppellF3 uses a "
                "numerical scheme whose values are not on a consistent sheet of F3 (spurious jumps across |x| = 1, "
                "complex values at real points of the negative quadrant); its rule is known for |x| < 1 (the "
                "principal value) and real x > 1, y > 0 (the F3 -> F2 formula)",
                hint="use the principal value (convention='principal') or an explicit path")
        if region == "formula":
            _check_lower(kind, params)
            closed = appell_f3_mathematica(*params, x, y)
            cost = 1.0e5
            c = Candidate("special_case", cost=cost, trust="numerically_enclosed",
                          nodes=[PlanNode("closed_form", f"Mathematica's rule: {api.to_text(e)} = the F3 -> F2 "
                                                         "connection formula (four F2(1/x, 1/y) terms)",
                                          identity=RULES["mathematica_f3_f2"],
                                          branch="principal powers (-x)^(-al), (-y)^(-al'); F2 principal (limit "
                                                 "from below on its cuts)", cost=cost),
                                 PlanNode("evaluate", "certified values of the four F2 heads (Pfaffian transport)")],
                          params={"closed": closed, "rules": ["mathematica_f3_f2"]},
                          reason="convention='mathematica' (Mathematica's AppellF3 outside the unit bidisk)")
            c.status = "chosen"
            plan = Plan(e, None, digits, goal, "auto", allow, certified, path, "auto", [c], c, [],
                        signature=("appell", kind, "mathematica"))
            plan.runner = _run_appell
            return plan
    for v in (*params, x, y):
        if api.free_symbols(v):
            raise UnsupportedDomainError(f"hyper_plan needs numerical parameters and arguments: {api.to_text(e)}",
                                         hint="substitute values (substitutions=...)")
    _check_lower(kind, params)
    m = _canon(method)
    allow = tuple(_canon(a) for a in allow) if allow else None
    xc, yc = _cx(x), _cx(y)
    g = _series_ratio(kind, xc, yc)
    rank = 3 if kind == 1 else 4
    cands = []

    def allowed(meth):
        return (m == "auto" or meth == m) and (not allow or meth in allow)

    # special case
    if path is not None:
        cands.append(Candidate("special_case", "not_applicable", "a path selects a sheet: only the Pfaffian germ "
                                                                 "follows it"))
    else:
        r = reduce_head(e)
        if r is None:
            cands.append(Candidate("special_case", "not_applicable", "no exact reduction to 2F1 applies (RULES)"))
        else:
            closed, rules = r
            cost = 250.0
            cands.append(Candidate("special_case", cost=cost, trust="numerically_enclosed",
                                   nodes=[PlanNode("closed_form", f"{api.to_text(e)} = {api.to_text(closed)}",
                                                   identity="; ".join(RULES[x] for x in rules),
                                                   assumptions=("each rule's precondition decided exactly",),
                                                   branch="principal sheet (radial continuation)", cost=cost),
                                          PlanNode("evaluate", "Arb evaluation of the 2F1 closed form", cost=30)],
                                   params={"closed": closed, "rules": rules},
                                   reason="exact reduction to 2F1 (symbolically certified relation), value by Arb"))
    # the double series
    if path is not None:
        cands.append(Candidate("appell_series", "not_applicable", "a path selects a sheet"))
    elif g <= 0.75:
        n = (digits + 5) / max(1e-9, -math.log10(max(g, 1e-300))) if g > 0 else 1
        cost = 30 + 0.8 * n * n * (1 + digits / 60)
        cands.append(Candidate("appell_series", cost=cost, trust="numerically_enclosed",
                               nodes=[PlanNode("series", f"the double series of F{kind} summed to total degree ~{n:.0f} "
                                                         "with a rigorous tail bound (cpp/holonomic horn_sum)",
                                               identity=f"DLMF 16.13.{kind}; tail lemma of pfaffian.hpp: g = "
                                                        f"{g:.3g} < 1",
                                               assumptions=("lower parameters not at non-positive integers",),
                                               branch="none (inside the region of convergence)", cost=cost)],
                               reason="inside the region of the certified tail bound"))
    else:
        cands.append(Candidate("appell_series", "not_applicable",
                               f"g = {g:.3g} > 0.75: outside the comfortable region of the double series' tail bound"))
    # Pfaffian transport
    from .continuation import qqi
    if qqi(x) is None or qqi(y) is None or any(qqi(v) is None for v in params):
        cands.append(Candidate("pfaffian_transport", "not_applicable",
                               "needs exact (Gaussian) rational parameters and point"))
    else:
        dist = max(abs(xc), abs(yc))
        cost = (3000 if rank == 3 else 25000) * (1 + digits / 40) * (1 + 0.3 * math.log2(1 + dist))
        if path is None and g <= 0.75:
            cost *= 0.5     # no transport segment, only the series vector
        br = ("the given path (its winding vector is the sheet label)" if path is not None else
              "the radial path s (x, y), 0 < s <= 1 (principal sheet; BranchRequired if it meets the singular locus)")
        try:
            from .multi import numeric_system
            Hs, pts = appell_series(e)
            on = numeric_system(Hs).on_locus(pts) if pts is not None else []
        except Exception:  # noqa: BLE001 - only for the explanation
            on = []
        if on:
            br += ("; the point lies on " + ", ".join(api.to_text(f) + " = 0" for f in on) + ": the value is the "
                   "limit along the last segment (restricted scalar equation, certified connection to its Frobenius "
                   "basis at the point; finite when the other local exponents have Re > 0; hypergeom/locus.py)")
        cands.append(Candidate("pfaffian_transport", cost=cost, trust="numerically_enclosed",
                               nodes=[PlanNode("series", "theta-vector (theta^s F) over the standard monomials at a "
                                                         "scaled start point, certified tail bound"),
                                      PlanNode("transport", f"certified Taylor transport of the rank-{rank} Pfaffian "
                                                            "system (cpp/holonomic/pfaffian)",
                                               identity="dY/dz_i = A_i Y, integrable (checked exactly, horn.py)",
                                               assumptions=("the path avoids the singular locus",), branch=br,
                                               cost=cost)],
                               params={"path": path}, reason="certified multivariate continuation (HG5)"))
    # mpmath
    if path is not None:
        cands.append(Candidate("mpmath", "not_applicable", "a path selects a sheet", trust="heuristic"))
    else:
        c = Candidate("mpmath", cost=2000 + 20 * digits, trust="heuristic",
                      nodes=[PlanNode("evaluate", f"mpmath.appellf{kind} (no error bound)")],
                      reason="non-certified comparator")
        if certified:
            c.status, c.reason = "rejected", "no enclosure (trust heuristic): needs certified=False"
        cands.append(c)
    best = None
    for c in cands:
        if not c.ok:
            continue
        if not allowed(c.method):
            c.status = "rejected"
            c.reason = (f"not requested (method={m!r})" if m != "auto" and c.method != m else
                        f"not in allow={list(allow)}") + f" ({c.reason})"
            continue
        if certified and c.trust not in ENCLOSED:
            continue
        pen = 1.0 if c.trust in ENCLOSED else 20.0
        goal_f = 1e6 if (goal == "symbolic_relation" and c.method != "special_case") or \
            (goal == "continuation" and c.method != "pfaffian_transport") else 1.0
        c.score = c.cost * pen * goal_f
        if best is None or c.score < best.score:
            best = c
    for c in cands:
        if c is best:
            c.status = "chosen"
        elif c.status == "applicable" and best is not None:
            c.reason = f"costlier than {best.method}: {c.reason}; score {c.score:.3g} vs {best.score:.3g}"
    plan = Plan(e, None, digits, goal, m, allow, certified, path, "auto", cands, best, [], signature=("appell", kind))
    plan.runner = _run_appell
    return plan


def _run_appell(plan, cand, digits: int, crosscheck: bool = False):
    from .planner import _Out, _escalate, _ball, ball_to_cball
    from .multi import multi_eval
    e = plan.target
    steps = [n.text for n in cand.nodes]
    if cand.method == "special_case":
        closed = cand.params["closed"]
        try:
            b, _ = _escalate(lambda dd: _ball(closed, dd), digits, tries=3)
        except NoCertifiedMethod:        # a q+1Fq beyond the disk (F3 on x = 1): the planner continues it
            from .numeric import hyper_eval
            b = _result_cball(hyper_eval(closed, digits=digits))
        out = _Out(b, steps)
        out.relation = closed
        return out
    if cand.method == "appell_series":
        b, _ = _escalate(lambda dd: ball_to_cball(api.evaluate(e, backend="arb", digits=dd)), digits, tries=2)
        return _Out(b, steps)
    if cand.method == "pfaffian_transport":
        H, pt = appell_series(e)
        path = cand.params.get("path")
        if path is not None:
            from .multi import multi_path
            pts = path if isinstance(path, list) and path and isinstance(path[0], tuple) else list(path)
            pts = multi_path(*pts)
            if pts[-1] != pt:
                raise UnsupportedDomainError(f"the path ends at {pts[-1]}, the point is {pt}")
            r = multi_eval(H, pt, digits=digits, path=pts)
        else:
            r = principal_value(H, pt, digits)
        out = _Out(r.ball, steps + list(r.germ.trace))
        out.sheet = (r.sheet if r.sheet != "path" else "principal (below the cut)") if path is None else \
            f"path, winding {r.germ.winding}"
        out.path = r.germ.path
        out.relation = r.germ
        return out
    if cand.method == "mpmath":
        import mpmath as mp
        d = describe_appell(e)
        kind, params, x, y = d
        from .continuation import qqi
        with mp.workdps(digits + 15):
            def mpv(v):
                q = qqi(v)
                if q is None:
                    return mp.mpc(_cx(v))
                return mp.mpc(mp.mpf(q.re.numerator) / q.re.denominator, mp.mpf(q.im.numerator) / q.im.denominator)
            args = [mpv(v) for v in (*params, x, y)]
            fn = getattr(mp, f"appellf{kind}")
            v = fn(*args)
        return _Out(None, steps, trust="heuristic", mp_value=v)
    raise UnsupportedDomainError(f"unknown Appell route {cand.method}")

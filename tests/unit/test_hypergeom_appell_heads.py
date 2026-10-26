"""The Appell heads appellF1..appellF4 in the core (hypergeometric engine integration): construction and L0,
surfaces (Mathematica both ways, LaTeX, FacetIR text), derivatives (Appell's d/dx, d/dy; parameters as derivative
heads), certified values inside (double series) and outside (HG5 Pfaffian continuation through the evaluator's hook)
the series regions, the cut convention (limit from below, as Mathematica), exact reductions in hyper_simplify, the
planner graph, and the Mathematica 15 comparison (tests/fixtures/hypergeom/appell.json, >= 40 agreeing points per
head)."""

import json
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.catalogue import function_catalogue
from wolfsymb.errors import BranchRequired, ParameterPole
from wolfsymb.hypergeom import hyper_eval, hyper_plan, hyper_simplify, horn, multi
from wolfsymb.hypergeom.appell import RULES, reduce_head

R, I = api.rational, api.I
FIXTURE = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "hypergeom" / "appell.json").read_text())
HEADS = {"appellF1": (api.appellF1, (R(1, 3), R(1, 2), R(2, 7), R(5, 4)), horn.appell_f1),
         "appellF2": (api.appellF2, (R(1, 3), R(1, 2), R(2, 7), R(5, 4), R(3, 5)), horn.appell_f2),
         "appellF3": (api.appellF3, (R(1, 3), R(1, 2), R(2, 7), R(3, 4), R(5, 4)), horn.appell_f3),
         "appellF4": (api.appellF4, (R(1, 3), R(2, 5), R(3, 4), R(5, 6)), horn.appell_f4)}
x, y, a, b, c = api.symbols("x y a b c")


def mpv(ball):
    mp.mp.dps = 80
    return mp.mpc(mp.mpf(ball.real), mp.mpf(ball.imag) if ball.imag not in ("", "0") else 0)


def arb(e, digits=40):
    return mpv(api.evaluate(e, backend="arb", digits=digits))


def close(u, v, digits):
    return abs(u - v) <= mp.mpf(10) ** (-digits) * max(abs(v), mp.mpf(10) ** -30)


# ---------------------------------------------------------------------------------------------- construction


def test_heads_construction_and_l0():
    assert api.appellF1(a, b, c, R(5, 4), 0, 0) == 1
    assert api.appellF1(0, b, c, R(5, 4), x, y) == 1
    assert api.appellF4(a, 0, c, R(5, 4), x, y) == 1
    assert api.appellF3(0, b, a, 0, c, x, y) == 1
    F = api.appellF2(a, b, c, R(1, 2), R(1, 3), x, y)
    assert F.kind == "call" and F.name == "appellF2" and len(F.args) == 7
    with pytest.raises(Exception):
        api.appellF1(a, b, c, x, y)          # arity 6


def test_surfaces_mathematica_latex_text_round_trips():
    for name, (ctor, params, _) in HEADS.items():
        F = ctor(*params, x, y)
        m = api.to_mathematica(F)
        assert m.startswith("Appell" + name[6:] + "[")
        assert api.from_mathematica(m) == F
        assert api.parse(api.to_text(F)) == F
    assert api.latex(api.appellF1(a, b, c, R(1, 2), x, y)) == \
        r"F_{1}\left(a; b, c; \frac{1}{2}; x, y\right)"
    assert api.latex(api.appellF3(a, b, c, x, y, x, y)).startswith(r"F_{3}\left(a, b; c, x; y; x, y")
    assert api.latex(api.appellF4(a, b, c, x, y, x)).startswith(r"F_{4}\left(a, b; c, x; y, x")
    assert api.to_mathematica(api.appellF1(a, b, c, R(1, 2), x, y), True) == "AppellF1[a, b, c, Rational[1, 2], x, y]"


def test_mathematica_derivative_heads_read_back():
    F = api.appellF1(a, b, c, R(1, 2), x, y)
    dx = api.from_mathematica("Derivative[0, 0, 0, 0, 1, 0][AppellF1][a, b, c, 1/2, x, y]")
    assert dx == api.diff(F, x)                                  # the closed form, as diff gives it
    da = api.from_mathematica("Derivative[1, 0, 0, 0, 0, 0][AppellF1][a, b, c, 1/2, x, y]")
    assert da == api.diff(F, a) and da.head.orders
    assert api.to_mathematica(da) == "Derivative[1, 0, 0, 0, 0, 0][AppellF1][a, b, c, 1/2, x, y]"


# ---------------------------------------------------------------------------------------------- derivatives


def test_derivative_formulas():
    b1, b2, c1, c2 = api.symbols("b1 b2 c1 c2")
    assert api.diff(api.appellF1(a, b1, b2, c, x, y), x) == a * b1 / c * api.appellF1(a + 1, b1 + 1, b2, c + 1, x, y)
    assert api.diff(api.appellF1(a, b1, b2, c, x, y), y) == a * b2 / c * api.appellF1(a + 1, b1, b2 + 1, c + 1, x, y)
    assert api.diff(api.appellF2(a, b1, b2, c1, c2, x, y), y) == \
        a * b2 / c2 * api.appellF2(a + 1, b1, b2 + 1, c1, c2 + 1, x, y)
    assert api.diff(api.appellF3(a, b, b1, b2, c, x, y), x) == a * b1 / c * api.appellF3(a + 1, b, b1 + 1, b2, c + 1, x, y)
    assert api.diff(api.appellF4(a, b, c1, c2, x, y), x) == a * b / c1 * api.appellF4(a + 1, b + 1, c1 + 1, c2, x, y)
    assert api.diff(api.appellF4(a, b, c1, c2, x, y), c1).head.orders      # a parameter: a derivative head


@pytest.mark.parametrize("name", sorted(HEADS))
@pytest.mark.parametrize("pt", [(R(1, 5), R(-1, 7)), (R(-5, 2), R(-3, 4))])
def test_derivatives_numerically(name, pt):
    """d/dx and d/dy against central differences of the certified values (inside and outside the series region)."""
    ctor, params, _ = HEADS[name]
    mp.mp.dps = 80
    h = mp.mpf(1) / 10 ** 12           # exact at 80 digits
    hq = R(1, 10 ** 12)
    for k in (0, 1):
        F = ctor(*params, x, y)
        var = (x, y)[k]
        d = api.diff(F, var)
        at = {x: pt[0], y: pt[1]}
        dv = arb(api.substitute(d, at), 40)
        up = dict(at)
        up[var] = at[var] + hq
        dn = dict(at)
        dn[var] = at[var] - hq
        fd = (arb(api.substitute(F, up), 45) - arb(api.substitute(F, dn), 45)) / (2 * h)
        assert close(dv, fd, 20), (name, pt, k)


def test_series_in_x_from_the_derivatives():
    t = api.symbol("t")
    s = api.series(api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), t, R(1, 3)), t, 0, 2)
    assert "appellF1(4/3, 3/2, 2/7, 9/4, 0, 1/3)" in str(s)


# ---------------------------------------------------------------------------------------------- values


@pytest.mark.parametrize("name", sorted(HEADS))
def test_inside_series_agrees_with_the_pfaffian_layer(name):
    ctor, params, fam = HEADS[name]
    H = fam(*params)
    for pt in [(R(1, 10), R(1, 20)), (R(1, 6) + I / 7, R(-1, 9))]:
        v = arb(ctor(*params, *pt), 30)
        g = multi.multi_eval(H, tuple(multi.qqi(p) for p in pt), digits=30)
        assert g.ball.agrees(v, 28)


@pytest.mark.parametrize("name", sorted(HEADS))
def test_outside_evaluate_goes_through_the_hook(name):
    ctor, params, fam = HEADS[name]
    H = fam(*params)
    pt = (-2, R(-3, 2))
    v = arb(ctor(*params, *pt), 30)
    g = multi.multi_eval(H, pt, digits=30)
    assert g.ball.agrees(v, 28)
    r = hyper_eval(ctor(*params, *pt), digits=30)
    assert r.method == "pfaffian_transport" and r.trust == "numerically_enclosed"
    assert "radial" in r.plan.explain()


def test_cut_convention_limit_from_below_as_mathematica():
    # AppellF1[1/3, 1/2, 2/7, 5/4, 2, 1/2] (Mathematica 15.0.1, N[.., 20]) = 1.1293575330487460388 - 0.5364151313023090 I
    # (Mathematica's further digits are not accurate: it agrees with the certified value to 17 digits only)
    v = arb(api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), 2, R(1, 2)), 30)
    assert close(v, mp.mpc("1.12935753304874603881816410285385293153", "-0.53641513130230900009677914243773057756"),
                 16)
    H = horn.appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))
    above = multi.multi_eval(H, (2, R(1, 2)), digits=25,
                             path=multi.multi_path((R(1, 10), R(1, 40)), (R(3, 2) + I / 2, R(1, 2)), (2, R(1, 2))))
    assert close(above.ball.to_mpc(40), v.conjugate(), 20)
    # a non-real point whose radial path meets the singular locus: the side is not defined
    with pytest.raises(BranchRequired):
        api.evaluate(api.appellF2(R(6, 5), R(7, 6), R(3, 2), R(-1, 2), R(-2, 7), 2 - I, 3 + I), backend="arb")


def test_f3_off_axis_mathematica_sheet_documented():
    # the radial value is Maple's (Bezuglov et al. 2026, eq. 6.38); Mathematica's AppellF3 is another sheet
    v = arb(api.appellF3(1, R(1, 2), R(1, 3), R(1, 4), R(1, 5), 2 - I, 3 + I), 20)
    assert close(v, mp.mpc("-1.81220920376590115833", "0.34259701270967699862"), 15)
    assert not close(v, mp.mpc("-3.77866473279736084582", "3.94348856148997376342"), 2)


def test_parameter_pole_and_symbolic_arguments():
    with pytest.raises(ParameterPole):
        api.evaluate(api.appellF1(R(1, 3), R(1, 2), R(2, 7), -1, R(-5, 2), R(1, 3)), backend="arb")
    with pytest.raises(Exception):
        hyper_plan(api.appellF1(a, R(1, 2), R(2, 7), R(5, 4), R(1, 3), R(1, 4)))


def test_catalogue_claims():
    cat = function_catalogue()
    for name, (ctor, params, _) in HEADS.items():
        ev = cat[name]["evaluators"]
        assert cat[name]["mathematica"] == "Appell" + name[6:]
        assert ev["arb_real"] and ev["arb_complex"] and ev["series"] and not ev["codegen_real"]
        api.evaluate(ctor(*params, R(1, 3), R(1, 4)), backend="arb")
        api.evaluate(ctor(*params, R(1, 3) + I / 5, R(1, 4)), backend="arb")
        with pytest.raises(Exception):
            w.codegen.compile([ctor(*params, x, R(1, 4))], [x])


# ---------------------------------------------------------------------------------------------- reductions


def test_reductions_symbolic():
    b1, b2, c1, c2 = api.symbols("b1 b2 c1 c2")
    F21 = api.hypergeometric2F1
    assert hyper_simplify(api.appellF1(a, b1, b2, c, x, 0)) == F21(a, b1, c, x)
    assert hyper_simplify(api.appellF1(a, b1, b2, c, 0, y)) == F21(a, b2, c, y)
    assert hyper_simplify(api.appellF1(a, b1, b2, c, x, x)) == F21(a, b1 + b2, c, x)
    assert hyper_simplify(api.appellF1(a, b1, b2, a, x, y)) == (1 - x) ** (-b1) * (1 - y) ** (-b2)
    assert hyper_simplify(api.appellF2(a, b1, b2, b1, c2, x, y)) == (1 - x) ** (-a) * F21(a, b2, c2, y / (1 - x))
    assert hyper_simplify(api.appellF3(a, b, b1, b2, c, x, 0)) == F21(a, b1, c, x)
    assert hyper_simplify(api.appellF4(a, b, c1, c2, 0, y)) == F21(a, b, c2, y)
    out, log = hyper_simplify(api.appellF1(1, 1, 1, 2, x, 0), explain=True)
    assert [r for _, rs in log for r in rs] == ["appell_axis", "log"]
    assert set(RULES) >= {"appell_axis", "appell_f1_diagonal", "appell_f4_bailey"}
    assert reduce_head(api.appellF1(a, b1, b2, c, x, y)) is None           # nothing generic


@pytest.mark.parametrize("pt", [(R(1, 3), R(1, 3)), (R(-3, 2), R(-3, 2)), (R(-5, 2), 0), (R(7, 2), 0)])
def test_f1_reductions_numerically(pt):
    F = api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), *pt)
    s = hyper_simplify(F)
    assert s != F
    assert close(arb(s, 30), arb(F, 30), 27)


@pytest.mark.parametrize("pt", [(R(-1, 2), R(1, 5)), (R(-3, 1), R(-2, 1)), (R(1, 10), R(1, 20)), (R(-4, 1), R(1, 2))])
def test_bailey_f4_numerically(pt):
    A, B, C1 = R(1, 3), R(2, 5), R(3, 4)
    F = api.appellF4(A, B, C1, A + B - C1 + 1, *pt)
    s = hyper_simplify(F)
    assert "appellF4" not in api.to_text(s)
    assert close(arb(s, 30), arb(F, 30), 27)


def test_f2_b_equals_c_numerically():
    F = api.appellF2(R(1, 3), R(1, 2), R(2, 7), R(1, 2), R(3, 5), R(-2, 1), R(1, 3))
    s = hyper_simplify(F)
    assert "appellF2" not in api.to_text(s)
    assert close(arb(s, 30), arb(F, 30), 27)


# ---------------------------------------------------------------------------------------------- planner


def test_planner_graph_for_appell():
    F = api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), R(1, 10), R(1, 20))
    assert hyper_plan(F).method == "appell_series"
    G = api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), R(1, 3), R(1, 3))
    p = hyper_plan(G)
    assert p.method == "special_case" and "F1(a; b1, b2; c; x, x)" in p.explain()
    H = api.appellF4(R(1, 3), R(2, 5), R(3, 4), R(5, 6), R(-3, 1), R(-2, 1))
    p = hyper_plan(H, digits=20)
    assert p.method == "pfaffian_transport"
    text = p.explain()
    for word in ("appell_series", "special_case", "mpmath", "rank-4"):
        assert word in text
    r = hyper_eval(H, digits=20, certified=False, method="mpmath")
    assert r.trust == "heuristic"
    # a path fixes the sheet: the value above the cut is the conjugate of the principal (below) one
    J = api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), 2, R(1, 2))
    below = hyper_eval(J, digits=20)
    above = hyper_eval(J, digits=20, path=[(R(1, 10), R(1, 40)), (R(3, 2) + I / 2, R(1, 2)), (2, R(1, 2))])
    assert above.method == "pfaffian_transport" and "winding" in above.sheet
    assert close(mpv(above.value), mpv(below.value).conjugate(), 18)


# ---------------------------------------------------------------------------------------------- Mathematica


def _mma(p):
    m = p["mathematica"]
    mp.mp.dps = 60
    return mp.mpc(mp.mpf(m["re"]), mp.mpf(m["im"]) if m["im"] else 0)


def _expr(p):
    E = lambda s: api._as_expr(Fr(s))      # noqa: E731
    ctor = getattr(api, "appell" + p["head"][6:])
    return ctor(*[E(q) for q in p["params"]], E(p["x"][0]) + E(p["x"][1]) * I, E(p["y"][0]) + E(p["y"][1]) * I)


@pytest.mark.parametrize("head", ["AppellF1", "AppellF2", "AppellF3", "AppellF4"])
def test_mathematica_reference_points(head):
    """>= 40 points per head agree with Mathematica 15.0.1 to >= 25 digits (inside the series regions and real points
    outside where Mathematica's convention is the principal one); the other fixture entries are documented
    disagreements (Mathematica inaccurate / another sheet / unevaluated)."""
    pts = [p for p in FIXTURE["points"] if p["head"] == head]
    agree = [p for p in pts if p["status"] == "agree"]
    assert len(agree) >= 40
    for p in agree:
        v = arb(_expr(p), 27)
        assert close(v, _mma(p), 25), (p["id"], p["x"], p["y"])


# ---------------------------------------------------------------------------------------------- singular components
# Points on components not through the origin (gap closure: hypergeom/locus.py and the unit-argument rules)

G = api.gamma
P1 = (R(1, 3), R(1, 2), R(2, 7), R(9, 4))            # F1: c - a - b1 = 17/12 > 0


def _f1_unit(yv):
    A, B1, B2, C = P1
    return G(C) * G(C - A - B1) / (G(C - A) * G(C - B1)) * api.hypergeometric2F1(A, B2, C - B1, yv)


@pytest.mark.parametrize("yv", [R(1, 2), R(-3), 2, R(1, 2) - 2 * I, 5])
def test_f1_on_x_equal_1_closed_form(yv):
    # the rule appell_f1_unit (evaluator hook) and the generic certified limit (multi_eval) agree with Gauss's sum
    ref = arb(_f1_unit(yv), 40)
    assert close(arb(api.appellF1(*P1, 1, yv), 30), ref, 28)
    if yv not in (2, 5):     # on the cut y > 1 the generic route needs the below path (tested through the hook)
        H = horn.appell_f1(*P1)
        r = multi.multi_eval(H, (Fr(1), multi.qqi(yv)), digits=30)
        assert r.ball.agrees(ref, 28)
        assert any("limit" in t for t in r.germ.trace)


def test_f1_generic_limit_complex_and_y_equal_1():
    H = horn.appell_f1(*P1)
    for yv in (1 + I, R(3, 2) + R(1, 2) * I):
        r = multi.multi_eval(H, (Fr(1), multi.qqi(yv)), digits=30)
        assert r.ball.agrees(arb(_f1_unit(yv), 40), 28)
    A, B1, B2, C = P1         # y = 1 (symmetric rule), c - a - b2 > 0
    ref = arb(G(C) * G(C - A - B2) / (G(C - A) * G(C - B2)) * api.hypergeometric2F1(A, B1, C - B2, R(1, 2)), 40)
    assert close(arb(api.appellF1(*P1, R(1, 2), 1), 30), ref, 28)
    assert reduce_head(api.appellF1(*P1, R(1, 2), 1))[1] == ["appell_f1_unit"]
    assert reduce_head(api.appellF1(a, R(1, 2), R(2, 7), R(9, 4), 1, y)) is None   # condition not decided


def test_limit_raises_when_infinite():
    with pytest.raises(w.errors.NoCertifiedMethod, match="no finite limit"):
        api.evaluate(api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(3, 4), 1, R(1, 2)), backend="arb", digits=20)
    with pytest.raises(w.errors.NoCertifiedMethod, match="no finite limit"):      # F4: exponent -17/6 on the conic
        api.evaluate(api.appellF4(R(3, 2), R(5, 3), R(1, 2), R(1, 3), R(1, 4), R(1, 4)), backend="arb", digits=20)


def test_f2_on_x_equal_1_and_x_plus_y_equal_1():
    p = (R(1, 3), R(1, 2), R(2, 7), R(9, 4), R(5, 3))
    v1 = arb(api.appellF2(*p, 1, R(-1, 5)), 30)
    v2 = arb(api.appellF2(*p, R(1, 2), R(1, 2)), 30)
    # Euler double integrals (Mathematica NIntegrate, ~12 digits)
    assert close(v1, mp.mpf("1.10863130916925"), 11)
    assert close(v2, mp.mpf("1.0890893696862254"), 12)
    # convergence of the principal values toward the limit (deviation ~ delta: the analytic part)
    near = arb(api.appellF2(*p, 1 - R(1, 10 ** 8), R(-1, 5)), 25)
    assert abs(near - v1) < 1e-8 and abs(near - v1) > 1e-10


def test_f3_on_x_equal_1():
    p = (R(1, 3), R(1, 2), R(2, 7), R(1, 5), R(9, 4))
    a1, a2, b1, b2, C = p
    H = horn.appell_f3(*p)
    for yv in (R(1, 5), R(-3), R(1, 2) + I, R(3, 2)):
        closed = G(C) * G(C - a1 - b1) / (G(C - a1) * G(C - b1)) * api.hypergeometricPFQ([a2, b2, C - a1 - b1],
                                                                                       [C - a1, C - b1], yv)
        ref = __import__("wolfsymb.hypergeom.appell", fromlist=["x"])._result_cball(hyper_eval(closed, digits=35))
        assert close(arb(api.appellF3(*p, 1, yv), 30), ref.to_mpc(60), 28)
        if yv in (R(1, 5), R(1, 2) + I):     # (the radial path to (1, -3) crosses xy = x + y: a cut for multi_eval)
            assert multi.multi_eval(H, (Fr(1), multi.qqi(yv)), digits=30).ball.agrees(ref, 28)
    assert reduce_head(api.appellF3(*p, 1, R(1, 5)))[1] == ["appell_f3_unit"]
    # (1, 1): both unit rules' conditions hold
    assert close(arb(api.appellF3(*p, 1, 1), 25), mp.mpf("1.14066761774810489816093862556810511"), 23)


@pytest.mark.parametrize("X", [R(1, 3), R(1, 5), R(1, 2) + R(1, 4) * I])
def test_f4_on_the_conic_bailey(X):
    # F4(a, b; c, a + b - c + 1; X^2, (1 - X)^2): the conic sqrt(x) + sqrt(y) = 1 (exponent c1 + c2 - a - b - 1/2)
    A, B, C1 = R(1, 3), R(1, 2), R(5, 4)
    C2 = A + B - C1 + 1
    xv, yv = api.expand(X ** 2), api.expand((1 - X) ** 2)
    ref = arb(api.hypergeometric2F1(A, B, C1, X) * api.hypergeometric2F1(A, B, C2, 1 - X), 40)
    assert close(arb(api.appellF4(A, B, C1, C2, xv, yv), 30), ref, 28)


def test_f4_conic_generic_parameters_converge():
    p = (R(1, 3), R(1, 2), R(9, 4), R(5, 3))
    lim = arb(api.appellF4(*p, R(1, 4), R(1, 4)), 25)
    near = arb(api.appellF4(*p, R(1, 4) * (1 - R(1, 10 ** 8)), R(1, 4) * (1 - R(1, 10 ** 8))), 25)
    assert abs(near - lim) < 1e-8
    assert "limit" in hyper_plan(api.appellF4(*p, R(1, 4), R(1, 4))).explain()


# ---------------------------------------------------------------------------------------------- convention="mathematica"

F3M = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "hypergeom" /
                  "appell_f3_mathematica.json").read_text())
F3P = [R(*map(int, s.split("/"))) if "/" in s else R(int(s)) for s in F3M["params"]]


def _qr(s):
    return R(*map(int, s.split("/"))) if "/" in s else R(int(s))


def _f3_mathematica_points(fast_only):
    pts = [(p["x"], p["y"], p["re"], p["im"], 20, F3P) for p in F3M["quadrant"]]
    pts += [(q["x"][0], q["y"][0], q["mathematica"]["re"], q["mathematica"]["im"], 40, [_qr(s) for s in q["params"]])
            for q in FIXTURE["points"] if q["id"] in (121, 122, 156, 161)]
    if fast_only:
        keep = {("9/2", "27/8"), ("23/8", "19/4"), ("23/4", "13/4"), ("17/8", "19/8"), ("45/8", "5/2"), ("2", "3"),
                ("13/4", "5/4")}
        pts = [p for p in pts if (p[0], p[1]) in keep]
    return pts


def _check_f3_mathematica(pts):
    for xs, ys, re, im, dig, par in pts:
        r = hyper_eval(api.appellF3(*par, _qr(xs), _qr(ys)), digits=dig + 3, convention="mathematica")
        assert close(mpv(r.value), mp.mpc(re, im), dig), (xs, ys)


def test_f3_mathematica_convention():
    _check_f3_mathematica(_f3_mathematica_points(True))
    # |x| < 1: Mathematica's value is the principal one
    q = next(p for p in FIXTURE["points"] if p["id"] == 120)
    r = hyper_eval(api.appellF3(*F3P, R(1, 4), R(11, 4)), digits=30, convention="mathematica")
    assert close(mpv(r.value), mp.mpc(q["mathematica"]["re"], q["mathematica"]["im"]), 28)
    # the rule is unknown where Mathematica uses its numerical scheme
    with pytest.raises(w.errors.NoCertifiedMethod, match="consistent sheet"):
        hyper_eval(api.appellF3(*F3P, -3, R(-7, 2)), digits=20, convention="mathematica")
    # other heads: Mathematica's convention is the principal one
    e = api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2))
    assert close(mpv(hyper_eval(e, digits=20, convention="mathematica").value), mpv(hyper_eval(e, digits=20).value),
                 19)
    with pytest.raises(ValueError):
        hyper_eval(api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2)), convention="maple")


@pytest.mark.skipif(not __import__("os").environ.get("WOLFSYMB_SLOW"), reason="32 points, ~2 min (WOLFSYMB_SLOW=1)")
def test_f3_mathematica_convention_full_corpus():
    _check_f3_mathematica(_f3_mathematica_points(False))

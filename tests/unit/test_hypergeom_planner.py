"""HG-07: the representation planner behind hyper_eval (HGE §10, §5.3-5.4, §12.5, H-B17) and the wave-1
follow-ups (resonant limits at infinity with numerical parameters, the Kummer-U family, U at large |z|)."""

import json
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import errors
from wolfsymb.hypergeom import (ContinuationPath, Family, annihilator, contiguous_relation, hyper, hyper_eval,
                                hyper_eval_batch, hyper_parameter_limit, hyper_plan, hyper_shift_reduce,
                                recurrent_hypergeom_case)
from wolfsymb.hypergeom.continuation import CBall
from wolfsymb.hypergeom.declare import as_family
from wolfsymb.hypergeom.planner import (DIRECTIONS, _ball_recurrence, _rec_data, _rec_polys, _analyse,
                                        ball_to_cball, clear_plan_cache, parameter_ladder, plan_cache_info)

R = w.rational
I = w.I
FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "hypergeom" / "reference.json"
HGE53 = w.hypergeometric2F1(R(1, 3), R(-7, 3), R(-1, 4), R(1, 3))


# ---------------------------------------------------------------------------------------------- HGE §5.3 / §12.5


def test_out_of_strip_by_euler_anchor_hge_5_3():
    plan = hyper_plan(HGE53, method="parameter_shifts", anchor="euler_integral", digits=80)
    assert plan.target == HGE53 and plan.status == "ok"
    assert plan.method == "parameter_shifts"
    assert plan.anchor_satisfies("Re(c) > Re(b) > 0")          # Euler order: b is the integrated parameter
    assert not plan.anchor_satisfies("Re(c) < 0")
    assert plan.avoids_parameter_poles and plan.no_unhandled_singular_step
    assert "Euler" in plan.explain() and "contiguity" in plan.explain()
    v1 = plan.execute()
    v2 = hyper_eval(HGE53, method="flint", digits=100)
    assert v1.trust == "numerically_enclosed" and v2.method == "arb_direct"
    assert v1.agrees_with(v2, 78) and v1.overlaps(v2)
    # the anchor suggested in HGE §5.3 (b -> 2/3, c -> 7/4) as an explicit shift; a symbolic certificate on request
    v3 = hyper_eval(HGE53, method="parameter_shifts", anchor=(0, 3, 2), digits=80, crosscheck=True)
    assert v3.agrees_with(v2, 78)
    assert v3.crosscheck["certificate"] is True and v3.crosscheck["euler_quadrature_agrees"] is True


def test_parameter_shift_stability_hge_12_5():
    v1 = hyper_eval(HGE53, method="parameter_shifts", digits=100)
    v2 = hyper_eval(HGE53, method="flint", digits=120)
    assert v1.overlaps(v2) and v1.agrees_with(v2, 90)
    case = recurrent_hypergeom_case("minimal_solution")
    plan = hyper_plan(case, method="parameter_shifts", digits=50)
    assert plan.direction in {"backward_miller", "olver", "boundary_value", "fallback"}
    assert plan.predicted_condition > 1e100                     # naive forward would lose ~114 digits
    res = plan.execute()
    with mp.workdps(300):
        ref = case.reference(300)
    assert res.enclosure.contains(_qqi(ref, 80)) or res.enclosure.agrees(ref, 48)
    assert res.agrees_with(hyper_eval(case.target, digits=60), 48)
    assert res.crosscheck["propagation"] == "olver" and res.crosscheck["olver_vs_miller"] < 1e-45
    dom = recurrent_hypergeom_case("dominant_solution")
    plan = hyper_plan(dom, method="parameter_shifts", digits=40)
    assert plan.direction == "forward"
    assert plan.execute().agrees_with(hyper_eval(dom.target, digits=50), 38)


def _qqi(v, dps):
    with mp.workdps(dps):
        v = mp.mpc(v)
        return (Fraction(mp.nstr(v.real, dps)), Fraction(mp.nstr(v.imag, dps)))


@pytest.mark.parametrize("abcz,dvec", [(((1, 3), (1, 2), (3, 4), (1, 10)), (0, 0, 1)),
                                       (((1, 3), (1, 2), (3, 4), (1, 2)), (1, 0, 0)),
                                       (((2, 7), (-5, 3), (9, 4), (-3, 5)), (0, 1, 0))])
@pytest.mark.parametrize("path", ["real", "complex"])
def test_interval_recurrence_contains_the_truth(abcz, dvec, path):
    """Property: anchors inside their balls -> every propagated ball contains the true value (integer fixed-point
    path for real data, CBall path otherwise), stable or not."""
    (a, b, c, z) = abcz
    T = _analyse(w.hypergeometric2F1(R(*a), R(*b), R(*c), R(*z)))
    polys = _rec_polys(_rec_data(T, T.a, T.b, dvec))

    def par(n):
        return [mp.mpf(x[0]) / x[1] + n * k for x, k in zip((a, b, c), dvec)]
    with mp.workdps(90):
        ys = [mp.hyp2f1(*par(n), mp.mpf(z[0]) / z[1]) for n in range(41)]
    im = Fraction(1, 10 ** 90) if path == "complex" else 0
    y0 = CBall(Fraction(mp.nstr(ys[0], 40)), 0, Fraction(1, 10 ** 38), im)
    y1 = CBall(Fraction(mp.nstr(ys[1], 40)), 0, Fraction(1, 10 ** 38), im)
    for N in (2, 7, 20, 40):
        assert _ball_recurrence(polys, y0, y1, N, 140).contains(Fraction(mp.nstr(ys[N], 85)))


def test_interval_recurrence_is_rigorous_even_when_unstable():
    """Forward interval propagation of the minimal solution at low precision: the radius explodes but the ball
    still contains the true value (the certification route of the recurrence planner)."""
    T = _analyse(w.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), R(1, 10)))
    polys = _rec_polys(_rec_data(T, T.a, T.b, (0, 0, 1)))
    with mp.workdps(60):
        ys = [mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(3) / 4 + n, mp.mpf(1) / 10) for n in (0, 1, 30)]
    y0 = CBall(Fraction(mp.nstr(ys[0], 40)), 0, Fraction(1, 10 ** 38))
    y1 = CBall(Fraction(mp.nstr(ys[1], 40)), 0, Fraction(1, 10 ** 38))
    out = _ball_recurrence(polys, y0, y1, 30, 140)
    assert out.contains(Fraction(mp.nstr(ys[2], 55)))
    assert out.radius > 1e-20                               # ~28 digits lost in 30 steps (roots -9 and 1)


# ---------------------------------------------------------------------------------------------- plans per regime


def test_plans_per_regime():
    # |z| > 1 for 2F1: Arb first; without Arb a transformation edge (or transport)
    F = w.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), 3 + I)
    assert hyper_plan(F).method == "arb_direct"
    p = hyper_plan(F, allow=["transformation", "transport"])
    assert p.method in ("transformation", "transport")
    assert p.execute().agrees_with(hyper_eval(F, digits=40), 28)
    # near z = 1 with c - a - b in Z: the transformation edges are resonant -> the combined limit
    F = w.hypergeometric2F1(R(1, 3), R(1, 2), R(17, 6), R(99, 100))
    p = hyper_plan(F, allow=["transformation", "resonant_limit", "transport"])
    assert p.method == "resonant_limit"
    tr = next(c for c in p.candidates if c.method == "transformation")
    assert tr.status == "not_applicable" and "resonant" in tr.reason
    r = p.execute(crosscheck=True)
    assert r.agrees_with(hyper_eval(F, digits=40), 28)
    assert r.crosscheck["combined_laurent_valid"] and r.crosscheck["resonant_limit_mpmath_agrees"]
    # resonance at infinity (a - b in Z)
    F = w.hypergeometric2F1(R(1, 3), R(7, 3), R(5, 2), -50)
    r = hyper_eval(F, method="resonant_limit")
    assert r.agrees_with(hyper_eval(F, digits=40), 28)
    # off the principal sheet: a path -> the ODE germ, the sheet recorded
    F = w.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), R(1, 2))
    loop = ContinuationPath([R(1, 2), R(1, 2) + I, 2 + I, R(5, 2), 2 - I, R(1, 2) - I, R(1, 2)])
    p = hyper_plan(F, path=loop)
    assert p.method == "transport"
    arb = next(c for c in p.candidates if c.method == "arb_direct")
    assert arb.status == "not_applicable" and "sheet" in arb.reason
    r = p.execute()
    assert r.sheet != "principal" and "g[1]" in r.sheet and r.path is not None
    assert not r.agrees_with(hyper_eval(F), 5)                  # another sheet, another value
    # q+1Fq outside |z| < 1: the heads raise NoCertifiedMethod, the planner transports (or expands at infinity)
    P = w.hypergeometricPFQ([R(11, 6), R(-5, 2), R(1, 2)], [R(3), R(2, 5)], R(-1, 3) + I)
    p = hyper_plan(P)
    assert p.method in ("transport", "asymptotic")
    arb = next(c for c in p.candidates if c.method == "arb_direct")
    assert arb.status == "not_applicable" and "|z| < 1" in arb.reason
    # large |z| for 3F2: the convergent expansion at infinity is certified and cheaper than transport
    P = w.hypergeometricPFQ([R(11, 6), R(-5, 2), R(1, 2)], [R(3), R(2, 5)], 50 + 50 * I)
    p = hyper_plan(P)
    assert p.method == "asymptotic" and p.trust == "numerically_enclosed"
    tp = next(c for c in p.candidates if c.method == "transport")
    assert tp.status == "applicable" and tp.cost > p.chosen.cost
    assert p.execute().agrees_with(hyper_eval(P, method="transport"), 28)
    # q+1Fq at z = 1 (Re(sum b - sum a) > 0): the connection-matrix value
    P = w.hypergeometricPFQ([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], 1)
    r = hyper_eval(P, digits=40)
    assert r.method == "connection_value"
    with mp.workdps(60):
        assert r.enclosure.agrees(mp.mpf("1.020829733063658052827017703892711296756305121882"), 39)


def test_kummer_u_at_large_z_chooses_arb_or_asymptotics():
    """Wave-1 follow-up (c): the principal U germ at large |z| is Arb's value - the planner says why."""
    U = w.hypergeometricU(R(1, 3), R(1, 2), R(200))
    p = hyper_plan(U)
    assert p.method == "arb_direct"
    tp = next(c for c in p.candidates if c.method == "transport")
    assert tp.status == "rejected" and "recessive" in tp.reason             # the reason is recorded
    assert "recessive" in p.explain()
    asy = next(c for c in p.candidates if c.method == "asymptotic")
    assert asy.trust == "numerically_enclosed"                  # Olver's bound DLMF 13.7.5 applies
    r = hyper_eval(U, method="asymptotic", digits=30)
    assert r.trust == "numerically_enclosed" and r.agrees_with(hyper_eval(U, digits=40), 28)
    # outside Olver's region the expansion is heuristic: rejected when certified
    U2 = w.hypergeometricU(R(1, 3), R(1, 2), -60 + I)
    asy = next(c for c in hyper_plan(U2).candidates if c.method == "asymptotic")
    assert asy.status == "rejected" and asy.trust == "heuristic"


def test_goals_methods_and_trust():
    F = w.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), 3 + I)
    p = hyper_plan(F, goal="symbolic_relation")
    assert p.method == "transformation"
    r = p.execute()
    assert r.relation is not None and r.agrees_with(hyper_eval(F, digits=40), 28)
    p = hyper_plan(F, goal="continuation")
    assert p.method == "transport"
    p = hyper_plan(F, goal="fast_float", digits=50)
    assert p.digits <= 17
    # certified mode never returns an unenclosed value
    with pytest.raises(errors.NoCertifiedMethod):
        hyper_eval(F, method="mpmath")
    r = hyper_eval(F, method="mpmath", certified=False)
    assert r.trust == "heuristic" and "W_HEURISTIC" in r.warnings and r.enclosure is None
    with pytest.raises(errors.NoCertifiedMethod):                # a divergent 2F0 has no value at all
        hyper_eval(hyper([R(1, 3), R(1, 2)], [], R(1, 10)), certified=False)
    with pytest.raises(errors.ParameterPole):
        hyper_plan(w.hypergeometric2F1(1, 1, 0, R(1, 2)))
    with pytest.raises(ValueError):
        hyper_plan(F, method="no_such_method")
    # W_NEAR_SINGULAR: a point close to z = 1
    P = w.hypergeometricPFQ([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], R(9999, 10000))
    assert "W_NEAR_SINGULAR" in hyper_plan(P).warnings


def test_explain_determinism_and_replay():
    p1 = hyper_plan(HGE53, method="parameter_shifts", anchor="euler_integral", digits=40)
    p2 = hyper_plan(HGE53, method="parameter_shifts", anchor="euler_integral", digits=40)
    assert p1.to_dict() == p2.to_dict()                         # deterministic
    text = p1.explain()
    assert "chosen: parameter_shifts" in text and "alternatives:" in text
    assert "not requested (method='parameter_shifts')" in text
    for c in p1.candidates:
        assert c.reason or c is p1.chosen                       # every alternative says why it was not taken
    r1, r2 = p1.execute(), p1.replay()
    assert r1.enclosure.re == r2.enclosure.re and r1.enclosure.re_rad == r2.enclosure.re_rad
    assert hyper_eval(HGE53, plan=p1, digits=40).agrees_with(r1, 38)
    pa = hyper_plan(HGE53)
    pruned = [c for c in pa.candidates if c.status == "pruned"]
    assert pruned and all("lower bound" in pa.explain() for _ in pruned)
    assert pa.nodes and pa.edges == [] and pa.estimated_cost < 1000


def test_batch_reuses_cached_plans_h_b17():
    pts = [w.hypergeometric2F1(R(1, 3) + R(k, 1000), R(1, 2), R(3, 4) + R(k, 2000), 3 + R(k, 500) * I)
           for k in range(1000)]
    clear_plan_cache()
    t = time.perf_counter()
    res = hyper_eval_batch(pts, digits=30, allow=["transformation", "transport"])
    t_cached = time.perf_counter() - t
    info = plan_cache_info()
    assert info["hits"] >= 995 and info["misses"] <= 5
    assert all(r.trust == "numerically_enclosed" for r in res)
    assert sum(not r.plan.cached for r in res) == info["misses"]   # a new signature (e.g. c = 1 at k = 500) re-plans
    t = time.perf_counter()
    fresh = [hyper_eval(e, digits=30, allow=["transformation", "transport"]) for e in pts[:100]]
    t_fresh = (time.perf_counter() - t) * 10
    assert all(a.agrees_with(b, 28) for a, b in zip(res[:100], fresh))
    assert t_cached < t_fresh                                    # planning once is cheaper than planning 1000 times


def test_mathematica_fixture_through_auto():
    """All 341 reference points (Mathematica 15, 50 digits) through hyper_eval(method="auto"): values to >= 45
    digits (including the 3F2 continuations and the 3F2 at z = 1 that the heads cannot do), errors where
    Mathematica has none."""
    data = json.loads(FIXTURE.read_text())
    worst, methods = 99.0, set()
    for p in data["points"]:
        e = w.parse(p["input"])
        if p["value"] is None:
            with pytest.raises((errors.ParameterPole, errors.NoCertifiedMethod)) as exc:
                hyper_eval(e, digits=50)
            assert type(exc.value).__name__ == p["expect"]
            continue
        r = hyper_eval(e, digits=50, method="auto")
        assert r.trust in ("numerically_enclosed", "symbolically_certified")
        methods.add(r.method)
        with mp.workdps(60):
            ref = mp.mpc(mp.mpf(p["value"]["re"]), mp.mpf(p["value"]["im"]))
            got = r.enclosure.to_mpc(60) if r.enclosure is not None else mp.mpc(w.evaluate(r.exact, backend="arb",
                                                                                          digits=60).real)
            err = abs(got - ref) / abs(ref) if ref != 0 else abs(got)
        worst = min(worst, float(-mp.log10(err)) if err else 99.0)
    assert worst >= 45
    assert {"arb_direct", "transport", "connection_value"} <= methods


def test_linear_combinations_of_heads():
    P = w.hypergeometricPFQ([R(11, 6), R(-5, 2), R(1, 2)], [R(3), R(2, 5)], R(-1, 3) + I)
    F = w.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), R(1, 3))
    r = hyper_eval(2 * P + F + 1, digits=30)
    a, b = hyper_eval(P, digits=40), hyper_eval(F, digits=40)
    with mp.workdps(60):
        assert r.enclosure.agrees(2 * a.enclosure.to_mpc(60) + b.enclosure.to_mpc(60) + 1, 28)
    assert "head 2" in r.plan.explain()


def test_ball_conversion_is_an_enclosure():
    b = w.evaluate(w.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), R(1, 10)), backend="arb", digits=10)
    cb = ball_to_cball(b)
    with mp.workdps(50):
        v = mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(1) / 10)
    assert cb.contains(Fraction(mp.nstr(v, 45)))               # the printed midpoint is rounded: ulp added


# ---------------------------------------------------------------------------------------------- recurrence: helps


def test_parameter_ladder_forward_and_backward():
    G = w.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), R(1, 2))
    L = parameter_ladder(G, (1, 0, 0), 60, digits=30)
    assert L["method"] == "forward_interval" and len(L["values"]) == 61
    with mp.workdps(60):
        for n in (0, 17, 60):
            assert L["values"][n].agrees(mp.hyp2f1(mp.mpf(1) / 3 + n, mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(1) / 2), 29)
    G = w.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), R(1, 10))
    L = parameter_ladder(G, (0, 0, 1), 200, digits=30)         # minimal solution: backward from the top
    assert L["method"] == "backward_interval"
    with mp.workdps(60):
        for n in (0, 99, 200):
            assert L["values"][n].agrees(mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(3) / 4 + n, mp.mpf(1) / 10), 29)


# ---------------------------------------------------------------------------------------------- wave-1 follow-ups


@pytest.mark.parametrize("m", [-3, -2, -1, 0, 1, 2, 3])
def test_resonant_limit_at_infinity_numeric_parameters(m):
    """(a) a - b in Z at infinity with numerical parameters: the combined Laurent expansion is valid (the negative
    delta-orders cancel once Gamma(-1/6) = -7/6 Gamma(-7/6) is used) and evaluates correctly."""
    z = w.symbol("z")
    F = w.hypergeometric2F1(R(1, 3), R(1, 3) + m, R(5, 2), z)
    L = hyper_parameter_limit(F, at=w.oo)
    assert L.has_valid_combined_laurent_expansion
    with mp.workdps(40):
        ref = mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 3 + m, mp.mpf(5) / 2, -5)
        assert abs(L.evaluate(z=-5, dps=30) - ref) / abs(ref) < mp.mpf(10) ** -28


def test_resonant_limit_constraint_form():
    z = w.symbol("z")
    a, b = R(1, 3), R(4, 3)
    F = w.hypergeometric2F1(a, b, R(5, 2), z)
    L = hyper_parameter_limit(F, constraint=b - a, value=1)
    assert L.has_valid_combined_laurent_expansion and "valid" in repr(L) and "INVALID" not in repr(L)
    assert hyper_parameter_limit(w.hypergeometric2F1(a, R(13, 6), R(5, 2), z), constraint=R(5, 2) - a - R(13, 6),
                                 value=0).has_valid_combined_laurent_expansion


def test_kummer_u_family():
    """(b) Kummer U as a Family: U = z^(-a) 2F0(a, a-b+1; ; -1/z) with the gauge z^(-a); its module is U's own."""
    a, b, z = w.symbols("a b z")
    U = as_family(w.hypergeometricU(a, b, z))
    assert U.gauge == "kummer_u" and U.head() == w.hypergeometricU(a, b, z)
    th = w.symbol("hgtheta")
    L = annihilator(w.hypergeometricU(a, b, z))
    assert L == annihilator(w.hypergeometric1F1(a, b, z))      # Kummer's equation for U and M
    # DLMF 13.3.22, 13.3.10: U(a+1, b+1) = -U'/a, U(a, b+1) = U - U'  (theta = z d/dz)
    assert hyper_shift_reduce(U, Family.kummer_shift(1, 1)).coefficients == [0, -1 / (a * z)]
    assert hyper_shift_reduce(U, {"b": 1}).coefficients == [1, -1 / z]
    red = hyper_shift_reduce(U, {"a": 1})
    assert red.operator_certificate is not None and red.operator_certificate.proved
    # DLMF 13.3.7 and 13.3.8 exactly
    rel = contiguous_relation(U, [Family.kummer_shift(-1, 0), (0, 0), Family.kummer_shift(1, 0)])
    c = rel.coefficients
    assert w.together(c[1] / c[0] - (b - 2 * a - z)) == 0 and w.together(c[2] / c[0] - a * (a - b + 1)) == 0
    rel = contiguous_relation(U, [Family.kummer_shift(0, -1), (0, 0), Family.kummer_shift(0, 1)])
    c = rel.coefficients
    assert w.together(c[1] / c[0] - (1 - b - z) / (b - a - 1)) == 0 and w.together(c[2] / c[0] - z / (b - a - 1)) == 0
    # a numerical argument: exact coefficients, the expression with U heads, value against Arb
    Un = as_family(w.hypergeometricU(R(1, 3), R(1, 2), R(5, 2)))
    red = hyper_shift_reduce(Un, {"a": 3, "b": -1})
    assert red.target.head() == w.hypergeometricU(R(10, 3), R(-1, 2), R(5, 2))
    v = w.evaluate(red.expr(), backend="arb", digits=40)
    ref = w.evaluate(w.hypergeometricU(R(10, 3), R(-1, 2), R(5, 2)), backend="arb", digits=40)
    assert abs(complex(v) - complex(ref)) < 1e-35
    with mp.workdps(30):
        assert abs(Un.numeric(dps=30) - mp.hyperu(mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(5) / 2)) < 1e-28


def test_kummer_u_parameter_shifts_in_the_planner():
    U = w.hypergeometricU(R(-7, 3), R(1, 2), R(5, 2))
    p = hyper_plan(U, method="parameter_shifts", anchor="euler_integral", digits=50)
    assert p.anchor_satisfies("Re(a) > 0") and p.anchor_shift == (3, 0)
    assert p.execute().agrees_with(hyper_eval(U, digits=60), 48)
    r = hyper_eval(U, method="parameter_shifts", anchor={"a": 4, "b": -2}, digits=40)
    assert r.agrees_with(hyper_eval(U, digits=50), 38)


def test_directions_constant():
    assert DIRECTIONS == ("forward", "backward_miller", "olver", "boundary_value", "fallback")

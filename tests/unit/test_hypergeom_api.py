"""The public surface of the hypergeometric engine after the integration: top-level exports and their reference
records, script builtins, the planner routes added for q+1Fq near |z| = 1 (unit_argument), parameter derivatives
beyond the disk (parameter_derivative), divergent series under an explicit summation (divergent_summation), and the
Mathematica round trips of the derivative heads (C++ reader, FullForm, the notebook converter)."""

import io

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import api, reference
from wolfsymb import hypergeom as hg
from wolfsymb.errors import NoCertifiedMethod

R, I = api.rational, api.I
a, b, c, z, x, e = api.symbols("a b c z x e")

TOP = ["hyper", "hyper_eval", "hyper_simplify", "hyper_plan", "hyper_germ", "hyper_continue", "hyper_monodromy",
       "hyper_asymptotic", "hyper_epsilon_expand", "hyper_parameter_limit", "hyper_poles", "hyper_laurent",
       "contiguous_relation", "hyper_shift_reduce", "annihilator", "ContinuationPath",
       "appellF1", "appellF2", "appellF3", "appellF4"]
SCRIPT = ["appellF1", "appellF2", "appellF3", "appellF4", "hypergeometricPFQDerivative", "hyperPlan", "hyperGerm",
          "hyperContinue", "hyperMonodromy", "hyperAsymptotic", "hyperEpsilonExpand", "hyperParameterLimit",
          "hyperPoles", "hyperLaurent", "contiguousRelation", "hyperShiftReduce", "annihilator"]


def test_top_level_exports_and_records():
    for n in TOP:
        assert n in w.__all__, n
        assert reference.help_record(n) is not None, n
    assert w.ContinuationPath is hg.ContinuationPath
    # the rest stays under wolfsymb.hypergeom
    for n in ("multi_eval", "horn_series", "hyper_divergent", "pfq_near_one", "hyper_mb_representation"):
        assert n not in w.__all__ and hasattr(hg, n)
    assert reference.help_record("hyperPlan")["name"] == reference.help_record("hyper_plan")["name"]
    assert reference.help_record("AppellF1")["name"] == "appellF1"


def test_script_builtins_have_records_and_run():
    from wolfsymb.script import BUILTINS, run_text
    for n in SCRIPT:
        assert n in BUILTINS and reference.help_record(n) is not None, n
    out = io.StringIO()
    run_text("show(hyperPlan(hypergeometricPFQ({1/3, 1/2, 1/4}, {3/2, 7/4}, 999/1000), 20))\n"
             "show(hyperContinue(hypergeometric2F1(1, 1, 2, z), {1/2, 1 + I, 2}, 15))\n"
             "show(contiguousRelation(hypergeometric2F1(a, b, c, z)))\n"
             "show(N(appellF1(1/3, 1/2, 2/7, 5/4, -2, -3/2), 20))\n", out=out)
    text = out.getvalue()
    assert "chosen: unit_argument" in text and "1.5707963267948966" in text and "0.79205923395561415479" in text


# ---------------------------------------------------------------------------------------------- planner routes


def test_unit_argument_route_near_one():
    A, B = [R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)]
    for zz in (R(999, 1000) + I / 1000, 1 + I / 100, R(11, 10), R(11, 10) + R(3, 10) * I):
        F = api.hypergeometricPFQ(A, B, zz)
        p = hg.hyper_plan(F)
        assert p.method == "unit_argument", p.explain()
        r = p.execute(30)
        t = hg.hyper_eval(F, digits=30, method="transport")
        assert r.overlaps(t) and r.agrees_with(t, 28)
    # inside the disk away from 1 Arb's series is cheaper
    assert hg.hyper_plan(api.hypergeometricPFQ(A, B, R(9, 10) + R(3, 10) * I)).method == "arb_direct"
    # far from 1 the route does not apply (pfq_near_one would be the principal germ: transport)
    p = hg.hyper_plan(api.hypergeometricPFQ(A, B, -1 + I / 100))
    assert p.method != "unit_argument" and "1/2" in p.explain()
    # regularized: divided by prod Gamma(b)
    Fr = api.hypergeometricPFQRegularized(A, B, R(11, 10))
    r = hg.hyper_eval(Fr, digits=25)
    assert r.method == "unit_argument"
    ref = hg.hyper_eval(api.hypergeometricPFQ(A, B, R(11, 10)), digits=30)
    g = api.evaluate(1 / (api.gamma(R(3, 2)) * api.gamma(R(7, 4))), backend="arb", digits=30)
    mp.mp.dps = 40
    assert abs(mp.mpc(r.value.real, r.value.imag) - mp.mpc(ref.value.real, ref.value.imag) * mp.mpf(g.real)) < 1e-23


def test_parameter_derivative_route():
    D = api.substitute(api.diff(api.hypergeometricPFQ([a, R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], 2), a), {a: R(1, 3)})
    p = hg.hyper_plan(D, digits=20)
    assert p.method == "parameter_derivative" and "arb_direct: not_applicable" in p.explain()
    r = p.execute(20)
    # independent (non-certified) comparator: mpmath's numerical differentiation of its 3F2 at 2 - i0
    mp.mp.dps = 30
    f = lambda aa: mp.hyp3f2(aa, mp.mpf(1) / 2, mp.mpf(1) / 4, mp.mpf(3) / 2, mp.mpf(7) / 4,   # noqa: E731
                             mp.mpc(2, -1e-40))
    ref = mp.diff(f, mp.mpf(1) / 3)
    assert abs(mp.mpc(r.value.real, r.value.imag) - ref) < 1e-18
    # fixed heads: a derivative head of 2F1 beyond the disk, order 2
    D2 = api.substitute(api.diff(api.hypergeometric2F1(a, R(1, 2), R(7, 4), 3), a, 2), {a: R(1, 3)})
    assert hg.hyper_eval(D2, digits=20).method == "parameter_derivative"
    # inside the disk Arb's parameter series is cheaper
    D3 = api.substitute(api.diff(api.hypergeometric2F1(a, R(1, 2), R(7, 4), R(1, 3)), a), {a: R(1, 3)})
    assert hg.hyper_plan(D3).method == "arb_direct"
    # mixed derivatives beyond the disk: the block system of the derivative family (gap 2; values against
    # Mathematica in test_hypergeom_pderiv.py); checked here by the polarization of directional series
    D4 = hg.pfq_derivative_node([1, 0, 0], [1, 0], [R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], 2)
    r4 = hg.hyper_eval(D4, digits=20)
    assert r4.method == "parameter_derivative" and r4.trust == "numerically_enclosed"
    A, B = [R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)]
    s = [hg.pfq_directional_series(A, B, 2, v, 2, digits=20)[2]
         for v in ([1, 0, 0, 1, 0], [1, 0, 0, 0, 0], [0, 0, 0, 1, 0])]
    assert r4.enclosure.overlaps(s[0] - s[1] - s[2])


def test_divergent_summation_only_when_requested():
    G = api.hypergeometricPFQ([R(1, 3), R(1, 2)], [], R(-1, 2))
    p = hg.hyper_plan(G)
    assert p.status == "no_certified_method" and "summation=" in p.explain()
    with pytest.raises(NoCertifiedMethod):
        hg.hyper_eval(G)
    r = hg.hyper_eval(G, summation="mb")
    ref = hg.hyper_divergent(G, summation="mb")
    assert r.method == "divergent_summation" and r.trust == "numerically_enclosed"
    assert r.enclosure.overlaps(ref.value) and "summation=mb" in r.sheet
    # on the Stokes line a side is required
    S = api.hypergeometricPFQ([R(1, 3), R(1, 2)], [], R(1, 2))
    assert hg.hyper_plan(S, summation="mb").status == "no_certified_method"
    assert hg.hyper_eval(S, summation="mb", direction="below").method == "divergent_summation"
    # Borel is heuristic: only with certified=False
    assert hg.hyper_plan(G, summation="borel").status == "no_certified_method"
    assert hg.hyper_eval(G, summation="borel", certified=False).trust == "heuristic"


def test_appell_in_combinations_and_explain():
    H = api.appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2))
    r = hg.hyper_eval(H + 2 * api.hypergeometric2F1(R(1, 3), R(1, 2), R(1, 5), 3), digits=25)
    assert "pfaffian_transport" in r.plan.explain()
    assert w.hyper_plan(H).method == "pfaffian_transport"


# ---------------------------------------------------------------------------------------------- Mathematica round trips


def test_mathematica_derivative_round_trips():
    D = api.diff(api.hypergeometric2F1(a, b, c, z), a)
    m = api.to_mathematica(D)
    assert m == "Derivative[1, 0, 0, 0][Hypergeometric2F1][a, b, c, z]"
    assert api.from_mathematica(m) == D
    assert api.to_mathematica(D, True) == "Derivative[1, 0, 0, 0][Hypergeometric2F1][a, b, c, z]"
    # the z-derivative read from Mathematica is the closed form
    assert api.from_mathematica("Derivative[0, 0, 0, 1][Hypergeometric2F1][a, b, c, z]") == \
        api.diff(api.hypergeometric2F1(a, b, c, z), z)
    P = api.diff(api.hypergeometricPFQ([a, R(1, 2), R(1, 4)], [R(3, 2), b], z), a)
    m = api.to_mathematica(P)
    assert m == "Derivative[{1, 0, 0}, {0, 0}, 0][HypergeometricPFQ][{a, 1/2, 1/4}, {3/2, b}, z]"
    assert api.from_mathematica(m) == P
    full = api.to_mathematica(P, True)
    assert full.startswith("Derivative[List[1, 0, 0], List[0, 0], 0][HypergeometricPFQ]")
    # (p, q) = (2, 1): the fixed head's derivative head
    Q = api.from_mathematica("Derivative[{1, 0}, {0}, 0][HypergeometricPFQ][{a, 1/2}, {b}, z]")
    assert Q == api.diff(api.hypergeometric2F1(a, R(1, 2), b, z), a)
    # a z-order: the derivative in z of the node
    Z = api.from_mathematica("Derivative[{1, 0, 0}, {0, 0}, 1][HypergeometricPFQ][{a, 1/2, 1/4}, {3/2, b}, z]")
    assert Z == api.diff(P, z)
    for name in ("AppellF1", "AppellF2", "AppellF3", "AppellF4"):
        n = 6 if name in ("AppellF1", "AppellF4") else 7
        args = ", ".join(f"p{i}" for i in range(n - 2)) + ", x, y"
        e2 = api.from_mathematica(f"{name}[{args}]")
        assert e2.name == "appell" + name[6:] and api.to_mathematica(e2) == f"{name}[{args}]"


def test_notebook_converter_maps_the_names():
    from wolfsymb.convert import convert_text
    out = convert_text("f = AppellF1[a, b, c, d, x, y]\n"
                       "g = Derivative[{1, 0}, {0}, 0][HypergeometricPFQ][{a, b}, {c}, z]\n"
                       "h = Derivative[1, 0, 0, 0][Hypergeometric2F1][a, b, c, z]\n")
    assert "appellF1(a, b, c, d, x, y)" in out
    assert "hypergeometricPFQDerivative({1, 0}, {0}, {a, b}, {c}, z)" in out
    assert "hypergeometric2F1(a, b, c, z)" in out
    from wolfsymb.script import run_text
    buf = io.StringIO()
    run_text(out + "\nshow(g)\nshow(h)\n", out=buf)
    shown = buf.getvalue()
    assert "fderiv(hypergeometric2F1" in shown or "diff[a](hypergeometric2F1" in shown

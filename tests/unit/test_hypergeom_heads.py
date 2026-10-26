"""HG-01/HG-02: the hypergeometric heads (docs/hypergeom-contract.md §1).

Construction and L0, certified Arb values against the Mathematica oracle corpus
(tests/fixtures/hypergeom/reference.json, >= 300 points, compared to >= 45 digits, branch disagreements
reported), H-B01/H-B02/H-B05 style checks, derivatives and series in z, round trips through every surface."""

import json
import time
from pathlib import Path

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import errors
from wolfsymb.hypergeom import hyper, hyper_eval

r, I = w.rational, w.I
FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "hypergeom" / "reference.json"
REF = json.loads(FIXTURE.read_text())


def ball(e, digits=30):
    return w.evaluate(e, backend="arb", digits=digits)


def cval(e, digits=30):
    b = ball(e, digits)
    mp.mp.dps = digits + 10
    return mp.mpc(b.real, b.imag)


# ---------------------------------------------------------------- construction and L0

def test_heads_and_names():
    x = w.symbol("x")
    a, b, c = w.symbols("a b c")
    assert w.hypergeometric2F1(a, b, c, x).head.name == "hypergeometric2F1"
    assert w.hypergeometricU(a, b, x).head.name == "hypergeometricU"
    # pFq with (p, q) = (0, 1), (1, 1), (2, 1) are the fixed heads
    assert hyper([], [b], x) == w.hypergeometric0F1(b, x)
    assert hyper([a], [b], x) == w.hypergeometric1F1(a, b, x)
    assert hyper([a, b], [c], x) == w.hypergeometric2F1(a, b, c, x)
    assert hyper([a, b], [c], x, regularized=True) == w.hypergeometric2F1Regularized(a, b, c, x)
    assert w.hypergeometricPFQ([a], [b], x) == w.hypergeometric1F1(a, b, x)
    p = hyper([1, 2, a], [3, b], x)
    assert p.head.name == "hypergeometricPFQ" and [v.to_python() for v in p.args[:2]] == [3, 2]
    assert hyper([1], [2, 3], x, regularized=True).head.name == "hypergeometricPFQRegularized"
    # the layout is validated
    f = w.function("hypergeometricPFQ", -1)
    with pytest.raises(errors.ArityError):
        f(w.number(2), w.number(1), a, x)
    with pytest.raises(errors.ArityError):
        f(r(1, 2), w.number(1), a, b, x)
    with pytest.raises(errors.DeclarationConflictError):
        w.function("hypergeometricPFQ", 3)


def test_l0_trivial_values_only():
    x = w.symbol("x")
    a, b, c = w.symbols("a b c")
    assert w.hypergeometric2F1(a, b, c, 0) == 1 and w.hypergeometric1F1(a, b, 0) == 1
    assert w.hypergeometric0F1(b, 0) == 1 and hyper([a, b, 1], [c, 2], 0) == 1
    assert w.hypergeometric2F1(0, b, c, x) == 1 and w.hypergeometricU(0, b, x) == 1
    assert w.hypergeometric2F1Regularized(a, b, 3, 0) == r(1, 2)                 # 1/Gamma(3)
    assert w.hypergeometric2F1Regularized(a, b, -2, 0) == 0                      # 1/Gamma(-2) = 0
    assert w.hypergeometric2F1Regularized(a, b, c, 0) == w.gamma(c) ** -1
    assert hyper([a], [2, -1], 0, regularized=True) == 0
    # a terminating series with numeric parameters stays a head (hyper_simplify expands it)
    assert w.hypergeometric2F1(-2, r(1, 3), r(1, 5), x).kind == "call"
    assert w.hypergeometric2F1(a, b, c, x).kind == "call"


# ---------------------------------------------------------------- the Mathematica oracle corpus

def test_reference_fixture_shape():
    assert REF["schema"] == "wolfsymb-hypergeom-reference/1" and REF["mathematica_version"].startswith("15.")
    pts = REF["points"]
    assert len(pts) >= 300
    heads = {p["head"] for p in pts}
    assert heads == {"hypergeometric0F1", "hypergeometric0F1Regularized", "hypergeometric1F1",
                     "hypergeometric1F1Regularized", "hypergeometricU", "hypergeometric2F1",
                     "hypergeometric2F1Regularized", "hypergeometricPFQ", "hypergeometricPFQRegularized"}
    cats = {p["category"] for p in pts}
    for needed in ("2F1 |z|>1 off the cut", "2F1 on the cut z>1", "2F1 near z=1", "U on the cut z<0",
                   "2F1 terminating with a negative-integer lower parameter", "2F1 large parameters"):
        assert needed in cats


def test_values_agree_with_mathematica_to_45_digits():
    """Every point: >= 45 correct digits, or the expected typed error; branch disagreements (a conjugate value,
    i.e. the other side of a cut) are reported separately."""
    mp.mp.dps = 80
    agree, raised, branch, wrong = 0, 0, [], []
    for p in REF["points"]:
        e = w.parse(p["input"])
        if p.get("expect"):
            with pytest.raises(getattr(errors, p["expect"])):
                ball(e, 50)
            raised += 1
            continue
        b = ball(e, 55)
        v = mp.mpc(b.real, b.imag)
        m = mp.mpc(p["value"]["re"], p["value"]["im"])
        err = abs(v - m) / abs(m) if m != 0 else abs(v) * mp.mpf(10) ** 5   # an exact 0: |v| < 1e-50
        if err <= mp.mpf(10) ** -45:
            agree += 1
        elif abs(v - mp.conj(m)) / abs(m) <= mp.mpf(10) ** -40:
            branch.append((p["id"], p["input"]))
        else:
            wrong.append((p["id"], p["input"], mp.nstr(v, 20), mp.nstr(m, 20)))
    assert not branch, f"branch disagreements with Mathematica (other side of a cut): {branch}"
    assert not wrong, f"disagreements with Mathematica: {wrong}"
    assert agree >= 320 and agree + raised == len(REF["points"])


def test_independent_precisions_agree():
    """H-B02 style: the 100-digit ball lies inside the 50-digit one (Arb at independent precisions)."""
    for p in REF["points"][::7]:
        if p.get("expect"):
            continue
        e = w.parse(p["input"])
        lo, hi = cval(e, 50), cval(e, 100)
        mp.mp.dps = 120
        assert abs(lo - hi) <= abs(hi) * mp.mpf(10) ** -49, p["input"]


def test_high_precision_2f1():
    """H-B02: 2F1 at 1000 and 3000 digits, certified balls, in reasonable time."""
    e = w.hypergeometric2F1(r(1, 3), r(2, 7) + I / 5, r(5, 4), r(-7, 3) + I)
    t = time.time()
    b1 = ball(e, 1000)
    b3 = ball(e, 3000)
    assert time.time() - t < 30
    assert b1.certified and b3.certified and b1.real[:990] == b3.real[:990]


def test_hb01_batch_double_precision_vs_mpmath():
    """H-B01: 2F1 at random complex z, moderate parameters, 53-bit output, through evaluate_batch."""
    import random
    rng = random.Random(7)
    z = w.symbol("z")
    a, b, c = r(1, 3), r(-5, 4), r(7, 3)
    pts = [[complex(rng.uniform(-4, 4), rng.uniform(-4, 4))] for _ in range(300)]
    t = time.time()
    res = w.evaluate_batch([w.hypergeometric2F1(a, b, c, z)], [z], pts, digits=15)
    elapsed = time.time() - t
    assert res.counts()["finite"] == 300
    mp.mp.dps = 30
    for (zz,), v in zip(pts, res.values[:, 0]):
        ref = complex(mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(-5) / 4, mp.mpf(7) / 3, mp.mpc(zz)))
        assert abs(v - ref) <= 1e-13 * max(1, abs(ref))
    assert elapsed < 20


def test_hb05_termination_and_lower_poles():
    """H-B05: an upper parameter -n terminates before a lower -m (n <= m): a polynomial; n > m: a genuine pole
    (ParameterPole), while the regularized function is finite there."""
    x = r(3, 2)
    t = w.hypergeometric2F1(-2, r(1, 3), -5, x)                      # 1 + 2/15 x + (1/3)(4/3)/20 x^2 = 5/4
    assert ball(t).real.startswith("1.250000000000")
    with pytest.raises(errors.ParameterPole):
        ball(w.hypergeometric2F1(-6, r(1, 3), -5, x))
    with pytest.raises(errors.ParameterPole):
        ball(w.hypergeometric2F1(r(1, 3), r(1, 2), -2, x))
    with pytest.raises(errors.ParameterPole):
        ball(w.hypergeometric1F1(r(1, 3), 0, x))
    with pytest.raises(errors.ParameterPole):
        ball(hyper([1, 2, 3], [4, -1], r(1, 2)))
    assert ParameterPole_is_arithmetic()
    # regularized at the pole: z^(m+1) (a)_(m+1) (b)_(m+1)/(m+1)! 2F1(a+m+1, b+m+1; m+2; z)
    a, bb, m, zz = r(1, 3), r(1, 2), 2, r(1, 3)
    lhs = cval(w.hypergeometric2F1Regularized(a, bb, -m, zz))
    rhs = cval(zz ** 3 * w.mul(*[a + j for j in range(3)]) * w.mul(*[bb + j for j in range(3)]) / 6
               * w.hypergeometric2F1(a + 3, bb + 3, 4, zz))
    assert abs(lhs - rhs) < mp.mpf(10) ** -28
    # the regularized pFq at a pole (the shifted series of a (p+1)F(q+1))
    lhs = cval(hyper([1, 2, 3], [4, -1], r(1, 2), regularized=True))
    rhs = cval(r(3, 5) * r(1, 4) * w.hypergeometric2F1(4, 5, 6, r(1, 2)))   # z^2 (1)_2 (2)_2 (3)_2 / (2! 5! 0!) 2F1
    assert abs(lhs - rhs) < mp.mpf(10) ** -25
    # domain_info names the lower-parameter poles of the ordinary function only
    c = w.symbol("c")
    kinds = [en["kind"] for en in w.domain_info(w.hypergeometric2F1(1, 2, c, w.symbol("z"))).entries]
    assert "pole" in kinds and "cut" in kinds
    kinds = [en["kind"] for en in w.domain_info(w.hypergeometric2F1Regularized(1, 2, c, w.symbol("z"))).entries]
    assert "pole" not in kinds


def ParameterPole_is_arithmetic():
    return issubclass(errors.ParameterPole, ArithmeticError) and errors.ParameterPole.code == "E_PARAMETER_POLE"


def test_batch_statuses():
    z = w.symbol("z")
    res = w.evaluate_batch([w.hypergeometric2F1(r(1, 3), r(1, 2), -2, z), hyper([1, 2, 3], [4, 5], z)], [z],
                           [[0.5], [3.0]], digits=15)
    assert res.counts()["nonfinite"] == 2                      # a parameter pole is a pole
    assert w.BATCH_STATUS[res.status[0, 1]] == "finite"
    assert w.BATCH_STATUS[res.status[1, 1]] == "unsupported"   # 3F2 at |z| > 1: continuation is HG3/HG4


def test_special_points():
    # Gauss's sum at z = 1 (Re(c - a - b) > 0) and divergence otherwise
    v = cval(w.hypergeometric2F1(r(1, 2), r(1, 2), 2, 1))
    assert abs(v - 4 / mp.pi) < mp.mpf(10) ** -28
    with pytest.raises(errors.NumericalPrecisionError):
        ball(w.hypergeometric2F1(1, 1, 2, 1))
    # U(a, b, 0) = Gamma(1 - b)/Gamma(a - b + 1) for Re(b) < 1
    v = cval(w.hypergeometricU(r(1, 3), r(1, 2), 0))
    assert abs(v - mp.gamma(0.5) / mp.gamma(mp.mpf(5) / 6)) < mp.mpf(10) ** -28
    # p > q + 1 without termination, q+1Fq beyond the unit disc: no certified method yet
    with pytest.raises(errors.NoCertifiedMethod):
        ball(hyper([r(1, 3), r(1, 2)], [], r(1, 10)))
    with pytest.raises(errors.NoCertifiedMethod):
        ball(hyper([1, 2, 3], [4, 5], 2))
    # ... but terminating ones evaluate anywhere
    assert ball(hyper([-2, 1], [], 5)).real.startswith("41.000000")    # 1 - 2*5 + 2*2*25/2


def test_branch_cuts_as_mathematica():
    """2F1 on (1, inf) is continuous from below; U on (-inf, 0) from above (values from the fixture
    categories, and here against the limits)."""
    eps = r(1, 10 ** 40)
    e = w.hypergeometric2F1(r(1, 3), r(1, 2), r(1, 5), 3)
    below = w.hypergeometric2F1(r(1, 3), r(1, 2), r(1, 5), 3 - I * eps)
    above = w.hypergeometric2F1(r(1, 3), r(1, 2), r(1, 5), 3 + I * eps)
    v, vb, va = cval(e), cval(below), cval(above)
    assert abs(v - vb) < mp.mpf(10) ** -25 and abs(v - va) > mp.mpf(10) ** -2
    u = w.hypergeometricU(r(1, 3), r(2, 5), -7)
    ua = w.hypergeometricU(r(1, 3), r(2, 5), -7 + I * eps)
    assert abs(cval(u) - cval(ua)) < mp.mpf(10) ** -25


# ---------------------------------------------------------------- derivatives, ODEs, series

def test_derivatives_in_z():
    x = w.symbol("x")
    a, b, c = w.symbols("a b c")
    assert w.diff(w.hypergeometric2F1(a, b, c, x), x) == a * b / c * w.hypergeometric2F1(a + 1, b + 1, c + 1, x)
    assert w.diff(w.hypergeometric2F1Regularized(a, b, c, x), x) == a * b * w.hypergeometric2F1Regularized(a + 1, b + 1, c + 1, x)
    assert w.diff(w.hypergeometric1F1(a, b, x), x) == a / b * w.hypergeometric1F1(a + 1, b + 1, x)
    assert w.diff(w.hypergeometric1F1Regularized(a, b, x), x) == a * w.hypergeometric1F1Regularized(a + 1, b + 1, x)
    assert w.diff(w.hypergeometric0F1(b, x), x) == w.hypergeometric0F1(b + 1, x) / b
    assert w.diff(w.hypergeometric0F1Regularized(b, x), x) == w.hypergeometric0F1Regularized(b + 1, x)
    assert w.diff(w.hypergeometricU(a, b, x), x) == -a * w.hypergeometricU(a + 1, b + 1, x)
    assert w.diff(hyper([1, a, 2], [b, 3], x), x) == 2 * a / (3 * b) * hyper([2, a + 1, 3], [b + 1, 4], x)
    assert w.diff(hyper([1, a, 2], [b, 3], x, regularized=True), x) == 2 * a * hyper([2, a + 1, 3], [b + 1, 4], x, regularized=True)
    # parameters: an unevaluated derivative head (fixed heads); the variadic head gives the reserved head
    # hypergeometricPFQDerivative (HG4, docs/hypergeom-contract.md decisions log)
    d = w.diff(w.hypergeometric2F1(a, b, c, x), a)
    assert d.kind == "call" and d.head.orders == [1, 0, 0, 0]
    d = w.diff(hyper([1, a, 2], [b, 3], x), a)
    assert d.kind == "call" and d.name == "hypergeometricPFQDerivative"
    # numerically: d/da 3F2(1, a, 2; b, 3; x) at a = 1/3, b = 3/2, x = 1/2 (Arb parameter series) vs mpmath
    import mpmath
    val = w.evaluate(w.substitute(d, {a: w.rational(1, 3), b: w.rational(3, 2), x: w.rational(1, 2)}), backend="arb",
                     digits=25)
    with mpmath.workdps(40):
        ref = mpmath.diff(lambda t: mpmath.hyp3f2(1, t, 2, mpmath.mpf(3) / 2, 3, mpmath.mpf(1) / 2), mpmath.mpf(1) / 3)
    assert abs(complex(val) - complex(ref)) < 1e-14 * abs(complex(ref))
    # the regularized function at a pole, HGE §12.2: d/dz 2F1~(1, 1; 0; z) at 0 is 1
    reg = hyper([1, 1], [0], x, regularized=True)
    assert w.substitute(w.diff(reg, x), {x: 0}) == 1


@pytest.mark.parametrize("which", ["2F1", "1F1", "U", "0F1", "3F2"])
def test_odes_hold_numerically(which):
    """The defining ODEs, with the closed-form derivatives, at a point off the real axis (a check of d/dz and of
    the numerics together)."""
    x = w.symbol("x")
    a, b, c, z0 = r(1, 3), r(-2, 5), r(7, 4), r(2, 3) + I / 2
    if which == "2F1":
        F = w.hypergeometric2F1(a, b, c, x)
        ode = x * (1 - x) * w.diff(F, x, 2) + (c - (a + b + 1) * x) * w.diff(F, x) - a * b * F
    elif which in ("1F1", "U"):
        F = (w.hypergeometric1F1 if which == "1F1" else w.hypergeometricU)(a, b, x)
        ode = x * w.diff(F, x, 2) + (b - x) * w.diff(F, x) - a * F
    elif which == "0F1":
        F = w.hypergeometric0F1(b, x)
        ode = x * w.diff(F, x, 2) + b * w.diff(F, x) - F
    else:   # theta(theta + b1 - 1)(theta + b2 - 1) F = x (theta + a1)(theta + a2)(theta + a3) F
        A, B = [a, b, r(1, 2)], [c, r(5, 2)]
        F = hyper(A, B, x)
        def theta(G):
            return x * w.diff(G, x)
        def apply(shifts, G):
            out = G
            for s in shifts:
                out = theta(out) + s * out
            return out
        ode = apply([0] + [bb - 1 for bb in B], F) - x * apply(A, F)
        z0 = r(1, 3) + I / 4
    v = cval(w.substitute(ode, {x: z0}))
    assert abs(v) < mp.mpf(10) ** -25


def test_series_in_z():
    x = w.symbol("x")
    a, b, c = w.symbols("a b c")
    s = w.series(w.hypergeometric2F1(a, b, c, x), x, 0, 2)
    assert w.cancel(s.coefficient(2) - a * (a + 1) * b * (b + 1) / (2 * c * (c + 1))) == 0
    s = w.series(hyper([1, 2, 3], [4, 5], x), x, 0, 3)
    assert s.coefficient(3) == r(1 * 2 * 3, 4 * 5 * 6) * r(2 * 3 * 4, 5 * 6 * 7) * r(3 * 4 * 5, 1 * 2 * 3)
    s = w.series(w.hypergeometric1F1Regularized(a, -1, x), x, 0, 3)
    assert s.coefficient(0) == 0 and s.coefficient(1) == 0 and w.cancel(s.coefficient(2) - a * (a + 1) / 2) == 0
    # the series of a terminating 2F1 with a "pole" beyond termination stops
    s = w.series(w.hypergeometric2F1(-2, b, -5, x), x, 0, 8)
    assert s.coefficient(3) == 0 and s.coefficient(7) == 0
    with pytest.raises(errors.ParameterPole):
        w.series(w.hypergeometric2F1(1, b, -1, x), x, 0, 4)
    # at a regular point: Taylor coefficients from d/dz
    s = w.series(w.hypergeometric2F1(1, 1, 2, x), x, r(1, 2), 2)
    assert s.coefficient(1) == w.hypergeometric2F1(2, 2, 3, r(1, 2)) / 2
    s = w.series(hyper([1, 1, 1], [2, 2], x), x, r(1, 3), 1)
    assert s.coefficient(1) == r(1, 4) * hyper([2, 2, 2], [3, 3], r(1, 3))
    # branch points and cuts are refused (germs: HG3)
    for bad in [(w.hypergeometric2F1(a, b, c, x), 1), (w.hypergeometric2F1(a, b, c, x), 3), (w.hypergeometricU(a, b, x), 0),
                (w.hypergeometricU(a, b, x), -2)]:
        with pytest.raises(errors.UnsupportedDomainError):
            w.series(bad[0], x, bad[1], 2)
    # composition with an expanding argument
    s = w.series(w.hypergeometric0F1(r(3, 2), -x ** 2 / 4), x, 0, 4)
    mp.mp.dps = 30
    ref = mp.taylor(lambda t: mp.hyp0f1(1.5, -t ** 2 / 4), 0, 4)
    assert abs(float(w.evaluate(s.coefficient(4), backend="arb").real) - float(ref[4])) < 1e-14


# ---------------------------------------------------------------- surfaces and round trips

def _samples():
    x = w.symbol("x")
    a, b, c = w.symbols("a b c")
    return [w.hypergeometric0F1(b, x), w.hypergeometric0F1Regularized(b, x), w.hypergeometric1F1(a, b, x),
            w.hypergeometric1F1Regularized(a, b, x), w.hypergeometricU(a, b, x), w.hypergeometric2F1(a, b, c, x),
            w.hypergeometric2F1Regularized(a, b, c, x), hyper([1, a, r(1, 2)], [b, 3], x),
            hyper([a], [b, c], x, regularized=True), hyper([], [], x), hyper([a, 2], [], x)]


def test_round_trips():
    for e in _samples():
        assert w.parse(w.to_text(e)) == e
        assert w.from_mathematica(w.to_mathematica(e)) == e
        assert w.from_mathematica(w.to_mathematica(e, full_form=True)) == e
        assert w.deserialize(w.serialize(e)) == e
    x = w.symbol("x")
    assert w.to_mathematica(hyper([1, 2, 3], [4, 5], x)) == "HypergeometricPFQ[{1, 2, 3}, {4, 5}, x]"
    assert w.to_mathematica(hyper([], [], x)) == "HypergeometricPFQ[{}, {}, x]"
    assert w.from_mathematica("HypergeometricPFQ[{a, b}, {c}, x]") == w.hypergeometric2F1(w.symbol("a"), w.symbol("b"), w.symbol("c"), x)
    assert w.from_mathematica("Hypergeometric1F1Regularized[a, b, x]").head.name == "hypergeometric1F1Regularized"
    assert w.to_mathematica(hyper([1, 2, 3], [4, 5], x), full_form=True) == "HypergeometricPFQ[List[1, 2, 3], List[4, 5], x]"


def test_latex():
    x = w.symbol("x")
    a, b, c = w.symbols("a b c")
    assert w.latex(w.hypergeometric2F1(a, b, c, x)) == r"{}_{2}F_{1}\left(a, b; c; x\right)"
    assert w.latex(w.hypergeometric2F1Regularized(a, b, c, x)) == r"{}_{2}\tilde{F}_{1}\left(a, b; c; x\right)"
    assert w.latex(w.hypergeometric0F1(b, x)) == r"{}_{0}F_{1}\left(; b; x\right)"
    assert w.latex(hyper([1, 2, 3], [4, 5], x)) == r"{}_{3}F_{2}\left(1, 2, 3; 4, 5; x\right)"
    assert w.latex(w.hypergeometricU(a, b, x)) == r"U\left(a, b, x\right)"


def test_script_converter_and_sympy():
    import io
    from wolfsymb.convert import convert_text
    from wolfsymb.script import Interpreter
    buf = io.StringIO()
    it = Interpreter(buf, echo=True)
    it.echo_source = False
    it.run("hypergeometricPFQ({1, 2}, {3}, x)\nN(hypergeometric2F1(1/2, 1/2, 1, 1/3), 15)\n"
           "N(hypergeometricU(1, 2, 3), 10)\n", "<t>")
    out = buf.getvalue()
    assert "hypergeometric2F1(1, 2, 3, x)" in out and "1.10384577279721" in out
    ws = convert_text("Hypergeometric2F1[a, b, c, x] + HypergeometricPFQ[{1, 2, 3}, {4, 5}, x]")
    assert "hypergeometric2F1(a, b, c, x)" in ws and "hypergeometricPFQ({1, 2, 3}, {4, 5}, x)" in ws
    import sympy as sp
    x = w.symbol("x")
    e = hyper([1, 2, 3], [4, 5], x)
    s = w.to_sympy(e)
    assert isinstance(s, sp.hyper) and w.from_sympy(s) == e
    assert w.from_sympy(w.to_sympy(w.hypergeometric2F1(1, 2, 3, x))) == w.hypergeometric2F1(1, 2, 3, x)


def test_mathematica_package_has_w_functions():
    text = (Path(__file__).resolve().parents[2] / "mathematica" / "WolfSymb.wl").read_text()
    for name in ("Hypergeometric0F1", "Hypergeometric1F1", "HypergeometricU", "Hypergeometric2F1",
                 "Hypergeometric2F1Regularized", "HypergeometricPFQ", "HypergeometricPFQRegularized"):
        assert f'{{"{name}", "{name[0].lower() + name[1:]}"}}' in text


# ---------------------------------------------------------------- hyper_eval

def test_hyper_eval():
    x = w.symbol("x")
    regular = hyper([1, 1], [0], x, regularized=True)
    res = hyper_eval(regular, z=0, digits=80)
    assert res.equals_exact(0) and res.trust == "symbolically_certified"
    res = hyper_eval(w.hypergeometric2F1(r(1, 3), r(1, 2), r(1, 5), x), z=3, digits=40)
    assert res.trust == "numerically_enclosed" and res.value.certified and res.sheet == "principal"
    assert "acb_hypgeom_2f1" in res.plan.explain()
    res = hyper_eval(w.hypergeometric2F1(r(1, 3), r(4, 3), r(1, 5), x), z=r(1, 2))
    assert "AB" in res.plan.explain()                          # the a - b integer flag
    res = hyper_eval(w.hypergeometric2F1(-3, r(1, 3), -5, r(7, 2)))
    assert "terminating" in res.plan.explain()
    with pytest.raises(errors.ParameterPole):
        hyper_eval(w.hypergeometric2F1(1, 1, 0, x), z=r(1, 2))
    with pytest.raises(errors.NoCertifiedMethod):          # the heads (Arb) have no 3F2 continuation ...
        hyper_eval(hyper([1, 2, 3], [4, 5], 2), method="flint")
    assert hyper_eval(hyper([1, 2, 3], [4, 5], 2)).method in ("transport", "asymptotic")   # ... the planner (HG-07)


def test_series_agree_with_mathematica():
    """HG-02: Taylor coefficients at regular points (also off the real axis and for U, pFq) against
    Mathematica's Series (tests/fixtures/hypergeom/series.json, 40 digits)."""
    import re
    data = json.loads((FIXTURE.parent / "series.json").read_text())

    def num(s):
        m = re.fullmatch(r"(-?[0-9.]+)(?:``?[0-9.]*)?(?:\*\^(-?\d+))?", s)
        return mp.mpf(m.group(1)) * mp.mpf(10) ** int(m.group(2) or 0)

    x = w.symbol("x")
    assert len(data["series"]) >= 6
    for s in data["series"]:
        ser = w.series(w.parse(s["input"]), x, w.from_mathematica(s["point"]), 4)
        for k, (re_, im_) in enumerate(s["coefficients"]):
            v = cval(ser.coefficient(k), 38)
            m = mp.mpc(num(re_), num(im_))
            assert abs(v - m) <= mp.mpf(10) ** -35 * max(1, abs(m)), (s["input"], s["point"], k)

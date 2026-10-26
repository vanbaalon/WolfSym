"""HG-04/HG-05: declarations, θ-annihilators, contiguity operators, shift reduction with divisors and
certificates, stable parameter recurrences (docs/hypergeom-contract.md; HGE §5.1-5.4, §12.1, §12.5)."""

import itertools
import json
import pathlib
import random

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb.errors import InsufficientBoundaryData, NoStableRecurrence, SingularShiftOperator
from wolfsymb.hypergeom import (Family, ThetaOperator, annihilator, contiguous_relation, hyper_family,
                                hyper_shift_evaluate, hyper_shift_recurrence, hyper_shift_reduce,
                                propagate_recurrence, analyse_recurrence)
from wolfsymb.hypergeom.declare import as_family
from wolfsymb.hypergeom.shifts import ThreeTermRecurrence, contiguity_operator, plan_shift_path
from wolfsymb.hypergeom.system import to_mp

R = w.rational
a, b, c, z, n, s, nu = w.symbols("a b c z n s nu")
F21 = hyper_family([a, b], [c], z)
HEADS = hasattr(w, "hypergeometric2F1")
FIXTURES = pathlib.Path(__file__).resolve().parents[1] / "fixtures" / "hypergeom" / "reference.json"


def mpv(x):
    return to_mp(w.api._as_expr(x))


def theta_poly(expr_in_t, t):
    return ThetaOperator.from_polynomial(w.expand(expr_in_t), t, z)


# ---------------------------------------------------------------------------------------------- declarations


def test_annihilator_is_the_hypergeometric_operator():
    t = w.symbol("t")
    L = annihilator(F21)
    expect = theta_poly(t * (t + c - 1), t) - ThetaOperator.from_polynomial(w.expand((t + a) * (t + b)), t, z, left=z)
    assert L == expect
    assert L.order == 2 and F21.rank == 2


def test_one_declaration_generates_series_recurrence_and_ode():
    rec = F21.recurrence()
    cs = F21.coefficients(6)
    for k in range(5):
        lhs = w.substitute(rec.Q, {rec.n: k}) * cs[k + 1] - w.substitute(rec.P, {rec.n: k}) * cs[k]
        assert w.together(lhs) == 0
    # the operator kills the truncated series up to the truncation order
    L = annihilator(F21)
    out = L.apply_series(cs)
    assert all(w.together(v) == 0 for v in out[:5])
    assert F21.check_annihilator().proved


@pytest.mark.parametrize("fam", [
    hyper_family([a, b, R(1, 3)], [c, R(5, 2)], z),
    hyper_family([a], [b], z),
    hyper_family([], [b], z),
    hyper_family([a, b], [c], z, regularized=True),
    Family.from_ratio((n + s) ** 2 * z / ((n + 1) * (n + 2 * s)), n, z),
    Family.from_ratio(-z ** 2 / (4 * (n + 1) * (n + nu + 1)), n, z),       # 0F1(; nu+1; -z^2/4)
    Family.from_ratio((n ** 2 + 1) * z / ((n + 1) * (n + 3)), n, z),          # irreducible factor
])
def test_annihilator_certified(fam):
    cert = fam.check_annihilator()
    assert cert.proved, cert


def test_annihilator_through_the_heads():
    if not HEADS:
        pytest.skip("heads not available")
    h = w.hypergeometric2F1(a, b, c, z)
    L = annihilator(h)
    v = L.apply(h)
    vals = {a: R(1, 3), b: R(2, 7), c: R(5, 11), z: R(1, 5)}
    assert abs(complex(w.evaluate(w.substitute(v, vals), backend="arb", digits=30))) < 1e-28
    assert as_family(w.hypergeometricPFQ([a, b, c], [R(1, 2), R(3, 2)], z)).p == 3
    assert as_family(3 * w.hypergeometric1F1Regularized(a, b, z)).regularized


def test_annihilator_for_a_non_monomial_argument_numerically():
    H = hyper_family([a], [b], 1 - z)
    L = H.annihilator()
    mp.mp.dps = 30
    A, B, z0 = mp.mpf(1) / 3, mp.mpf(2) / 7, mp.mpf("0.3")
    f = lambda t: mp.hyp1f1(A, B, 1 - t)  # noqa: E731
    th = [f(z0), z0 * mp.diff(f, z0), z0 * mp.diff(f, z0) + z0 ** 2 * mp.diff(f, z0, 2)]
    vals = {a: R(1, 3), b: R(2, 7), z: R(3, 10)}
    tot = sum(mpv(w.substitute(cf, vals)) * th[k] for k, cf in enumerate(L.coeffs))
    assert abs(tot) < 1e-25


def test_system_exponents_rank_divisors():
    S = F21.system()
    ex = {str(k): [str(e) for e in v] for k, v in S.exponents.items()}
    assert ex == {"0": ["0", "1 - c"], "1": ["0", "c - a - b"], "oo": ["a", "b"]}
    kinds = {d.kind for d in S.divisors}
    assert {"lower_pole", "terminating", "reducible", "log_resonance_0", "log_resonance_inf",
            "log_resonance_1"} <= kinds
    S3 = hyper_family([a, b, R(1, 2)], [c, R(3, 4)], z).system()
    assert S3.rank == 3
    assert [str(e) for e in S3.exponents[w.number(1)]][:2] == ["0", "1"]
    # 1F1: infinity is irregular
    assert w.oo in hyper_family([a], [b], z).system().irregular
    # numerical parameters keep only the divisors that hold
    G = hyper_family([R(1, 3), R(1, 3)], [R(5, 2)], z)
    assert [d.kind for d in G.divisors()] == ["log_resonance_inf"]


# ---------------------------------------------------------------------------------------------- contiguity


def test_raising_relation_certified_hge_12_1():
    """(θ + a) F = a F(a + 1), with the operator identity rechecked in the Ore algebra."""
    red = hyper_shift_reduce(F21, (1, 0, 0))
    assert [str(x) for x in red.coefficients] == ["1", "1 / a"]
    assert red.certificate.proved and red.operator_certificate.proved
    assert [str(d) for d in red.divisor] == ["a = 0"]
    op = contiguity_operator(F21, "raise_upper", 0)
    assert op == (ThetaOperator.theta(z) + a) * ThetaOperator([1 / a], z)


@pytest.mark.parametrize("p,q", [(3, 2), (2, 2), (1, 2)])
def test_pfq_raising_and_lowering_certified(p, q):
    up = [w.symbol(f"a{i}") for i in range(1, p + 1)]
    lo = [w.symbol(f"b{j}") for j in range(1, q + 1)]
    F = hyper_family(up, lo, z)
    dim = p + q
    for i in range(dim):
        for k in (1, -1):
            v = [0] * dim
            v[i] = k
            red = hyper_shift_reduce(F, v)
            assert red.certificate.proved, (v, red.certificate)
            if (i < p and k == 1) or (i >= p and k == -1):
                assert red.operator_certificate.proved


def test_dlmf_three_term_relations_reproduced():
    # DLMF 15.5.11: (c-a)F(a-1) + (2a-c+(b-a)z)F + a(z-1)F(a+1) = 0
    rel = contiguous_relation(F21, [(-1, 0, 0), (0, 0, 0), (1, 0, 0)])
    dlmf = [c - a, 2 * a - c + (b - a) * z, a * (z - 1)]
    ratio = w.together(rel.coefficients[0] / dlmf[0])
    assert all(w.together(x - ratio * y) == 0 for x, y in zip(rel.coefficients, dlmf))
    assert rel.certificate.proved
    # DLMF 15.5.18 (c-direction): c(c-1)(z-1)F(c-1) + c(c-1-(2c-a-b-1)z)F + (c-a)(c-b)z F(c+1) = 0
    rel = contiguous_relation(F21, [(0, 0, -1), (0, 0, 0), (0, 0, 1)])
    dlmf = [c * (c - 1) * (z - 1), c * (c - 1 - (2 * c - a - b - 1) * z), (c - a) * (c - b) * z]
    ratio = w.together(rel.coefficients[0] / dlmf[0])
    assert all(w.together(x - ratio * y) == 0 for x, y in zip(rel.coefficients, dlmf))


def test_reduction_closed_forms_dlmf_cross_check():
    # F(a-1) from DLMF 15.5.11 solved for F(a-1) with F(a+1) = F + θF/a
    red = hyper_shift_reduce(F21, (-1, 0, 0))
    expect0 = w.together(-((2 * a - c + (b - a) * z) + a * (z - 1)) / (c - a))
    expect1 = w.together(-(a * (z - 1)) / (a * (c - a)))
    assert w.together(red.coefficients[0] - expect0) == 0
    assert w.together(red.coefficients[1] - expect1) == 0
    assert [str(d) for d in red.divisor] == ["a - c = 0"]


def test_gate_all_shifts_in_the_cube_numerically():
    """Every (m, n, k) in [-5, 5]^3 reduced to [F, θF] at a random rational point, checked against mpmath
    at 40 digits."""
    rng = random.Random(7)
    A, B, C = R(rng.randint(1, 9), 7), R(-rng.randint(1, 9), 11), R(rng.randint(1, 9), 13)
    Z = R(3, 10)
    H = hyper_family([A, B], [C], Z)
    mp.mp.dps = 50
    av, bv, cv, zv = mpv(A), mpv(B), mpv(C), mpv(Z)
    F0 = mp.hyp2f1(av, bv, cv, zv)
    F1 = zv * av * bv / cv * mp.hyp2f1(av + 1, bv + 1, cv + 1, zv)
    worst = 0
    for v in itertools.product(range(-5, 6), repeat=3):
        red = hyper_shift_reduce(H, v, certify=False)
        r0, r1 = (mpv(x) for x in red.coefficients)
        ref = mp.hyp2f1(av + v[0], bv + v[1], cv + v[2], zv)
        worst = max(worst, abs(r0 * F0 + r1 * F1 - ref) / abs(ref))
    assert worst < mp.mpf(10) ** -40


def test_gate_shifts_exact_by_series_certificate():
    rng = random.Random(11)
    H = hyper_family([R(2, 7), R(-3, 11)], [R(5, 13)], z)
    for _ in range(25):
        v = tuple(rng.randint(-5, 5) for _ in range(3))
        red = hyper_shift_reduce(H, v)
        assert red.certificate.proved, (v, red.certificate)
        assert red.check_numeric(None, R(1, 5)) < 1e-40


@pytest.mark.parametrize("v", [(2, -1, 3), (-3, 2, -1), (5, 5, 5), (-5, -5, -5)])
def test_generic_symbolic_shifts(v):
    red = hyper_shift_reduce(F21, v, certify=(sum(map(abs, v)) <= 6))
    if red.certificate is not None:
        assert red.certificate.proved
    vals = {a: R(1, 3), b: R(2, 7), c: R(5, 11)}
    assert red.check_numeric(vals, R(1, 5)) < 1e-40
    assert red.check_numeric(vals, R(-3, 1)) < 1e-40         # analytic continuation: same identity


def test_heads_route_for_reductions():
    if not HEADS:
        pytest.skip("heads not available")
    red = hyper_shift_reduce(F21, (2, -1, 1))
    vals = {a: R(1, 3), b: R(2, 7), c: R(5, 11), z: R(1, 5)}
    lhs = w.evaluate(w.substitute(red.expr(), vals), backend="arb", digits=40)
    rhs = w.evaluate(w.substitute(red.target.head(), vals), backend="arb", digits=40)
    assert abs(complex(lhs) - complex(rhs)) < 1e-35
    assert lhs.real[:35] == rhs.real[:35]
    H = hyper_family([R(1, 3), R(2, 7)], [R(5, 11)], R(1, 5))
    e = hyper_shift_reduce(H, (2, -1, 1)).expr()
    assert str(w.evaluate(e, backend="arb", digits=40))[:36] == str(
        w.evaluate(w.hypergeometric2F1(R(7, 3), R(-5, 7), R(16, 11), R(1, 5)), backend="arb", digits=40))[:36]


def test_against_mathematica_fixtures():
    if not FIXTURES.exists():
        pytest.skip("no fixtures yet")
    data = json.loads(FIXTURES.read_text())
    pts = [p for p in data["points"] if p.get("head") == "hypergeometric2F1" and "value" in p
           and p.get("category", "").startswith("2F1 real, |z|<1")][:12]
    if not pts:
        pytest.skip("no 2F1 fixtures")
    mp.mp.dps = 60
    done = 0
    for p in pts:
        args = [w.parse(x) for x in p["input"][len("hypergeometric2F1("):-1].split(",")]
        A, B, C, Z = args
        # reduce from the anchor (a - 1, b + 1, c + 2): the target is the fixture point
        anchor = hyper_family([A - 1, B + 1], [C + 2], Z)
        try:
            red = hyper_shift_reduce(anchor, (1, -1, -2), certify=False)
        except SingularShiftOperator:
            continue
        av, bv, cv, zv = (mpv(x) for x in (A - 1, B + 1, C + 2, Z))
        F0 = mp.hyp2f1(av, bv, cv, zv)
        F1 = zv * av * bv / cv * mp.hyp2f1(av + 1, bv + 1, cv + 1, zv)
        r0, r1 = (mpv(x) for x in red.coefficients)
        ref = mp.mpf(p["value"]["re"])
        assert abs(r0 * F0 + r1 * F1 - ref) <= mp.mpf(10) ** -45 * max(1, abs(ref)), p["input"]
        done += 1
    assert done >= 5


# ---------------------------------------------------------------------------------------------- divisors, paths


def test_path_avoids_a_singular_step_at_numerical_parameters():
    # a - c = -1: a monotone path would hit the step divisor a - c + 1 = 0
    G = hyper_family([R(1, 3), R(2, 7)], [R(4, 3)], z)
    red = hyper_shift_reduce(G, (2, -1, 3))
    for st in red.path:
        for d in st.divisors:
            assert d.holds() is not True
    assert red.certificate.proved
    assert red.check_numeric(None, R(1, 5)) < 1e-40


def test_singular_shift_raises():
    # b = c: F = (1 - z)^(-a) has rank 1; F(c + 1) is not in the span of F, θF
    G = hyper_family([R(1, 3), R(2, 3)], [R(2, 3)], z)
    with pytest.raises(SingularShiftOperator):
        hyper_shift_reduce(G, (0, 0, 1))
    with pytest.raises(SingularShiftOperator):
        contiguity_operator(hyper_family([0, b], [c], z), "raise_upper", 0)


def test_divisors_of_a_symbolic_reduction():
    red = hyper_shift_reduce(F21, (0, 0, 1))
    assert {str(d) for d in red.divisor} == {"a - c = 0", "b - c = 0"}
    red = hyper_shift_reduce(F21, (-2, 0, 0))
    assert {str(d) for d in red.divisor} == {"a - c = 0", "a - c - 1 = 0"}


def test_regularized_lowering_has_no_b_minus_one_divisor():
    Fr = hyper_family([a, b], [c], z, regularized=True)
    red = hyper_shift_reduce(Fr, (0, 0, -1))
    assert [str(x) for x in red.coefficients] == ["c - 1", "1"]
    assert red.divisor == [] and red.certificate.proved


def test_basis_of_shifted_functions():
    red = hyper_shift_reduce(F21, (2, 0, 0), basis=[(0, 0, 0), (1, 0, 0)])
    # F(a+2) from F(a), F(a+1) must agree with DLMF 15.5.11 at a + 1
    rel = contiguous_relation(F21, [(0, 0, 0), (1, 0, 0), (2, 0, 0)])
    k0, k1, k2 = rel.coefficients
    assert w.together(red.coefficients[0] + k0 / k2) == 0
    assert w.together(red.coefficients[1] + k1 / k2) == 0
    assert red.certificate.proved


def test_conditioning_goal():
    G = hyper_family([R(1, 3), R(1, 2)], [R(3, 4)], z)
    steps = plan_shift_path(G, (0, 0, 4), goal="conditioning", z=R(1, 10))
    assert len(steps) >= 4
    red = hyper_shift_reduce(G, (0, 0, 4), goal="conditioning", z=R(1, 10))
    assert red.check_numeric(None, R(1, 10)) < 1e-40


def test_user_family_parameter_shift():
    U = Family.from_ratio((n + s) ** 2 * z / ((n + 1) * (n + 2 * s)), n, z, t0=s)
    red = hyper_shift_reduce(U, {s: 1})          # 2F1(s, s; 2s; z) -> (s + 1) 2F1(s+1, s+1; 2s+2; z)
    assert red.shift == (1, 1, 2)
    assert red.certificate.proved
    mp.mp.dps = 40
    sv = mp.mpf(2) / 5
    zv = mp.mpf(3) / 10
    r0, r1 = (mpv(w.substitute(x, {s: R(2, 5), z: R(3, 10)})) for x in red.coefficients)
    F0 = sv * mp.hyp2f1(sv, sv, 2 * sv, zv)
    F1 = sv * zv * sv * sv / (2 * sv) * mp.hyp2f1(sv + 1, sv + 1, 2 * sv + 1, zv)
    ref = (sv + 1) * mp.hyp2f1(sv + 1, sv + 1, 2 * sv + 2, zv)
    assert abs(r0 * F0 + r1 * F1 - ref) < mp.mpf(10) ** -35


def test_out_of_strip_example_hge_5_3():
    """2F1(1/3, -7/3; -1/4; 1/3) from the Euler-integral anchor b -> 2/3, c -> 7/4 (HGE §5.3), 80 digits."""
    A = hyper_family([R(1, 3), R(2, 3)], [R(7, 4)], z)
    red = hyper_shift_reduce(A, (0, -3, -2))
    assert red.certificate.proved
    for st in red.path:
        assert all(d.holds() is not True for d in st.divisors)
    mp.mp.dps = 130

    def euler(a_, b_, c_, x):
        f = lambda t: t ** (b_ - 1) * (1 - t) ** (c_ - b_ - 1) * (1 - x * t) ** (-a_)  # noqa: E731
        return mp.gamma(c_) / (mp.gamma(b_) * mp.gamma(c_ - b_)) * mp.quad(f, [0, mp.mpf(1) / 2, 1])

    a_, b_, c_, x = mp.mpf(1) / 3, mp.mpf(2) / 3, mp.mpf(7) / 4, mp.mpf(1) / 3
    F0 = euler(a_, b_, c_, x)
    F1 = x * a_ * b_ / c_ * euler(a_ + 1, b_ + 1, c_ + 1, x)
    r0, r1 = (mpv(w.substitute(cf, {z: R(1, 3)})) for cf in red.coefficients)
    ref = mp.hyp2f1(mp.mpf(1) / 3, -mp.mpf(7) / 3, -mp.mpf(1) / 4, x)
    assert abs(r0 * F0 + r1 * F1 - ref) / abs(ref) < mp.mpf(10) ** -80


# ---------------------------------------------------------------------------------------------- stability


def test_shift_recurrence_matches_dlmf():
    rec = hyper_shift_recurrence(F21, (1, 0, 0))
    m = rec.n
    dlmf = [(a + m) * (z - 1), 2 * (a + m) - c + (b - a - m) * z, c - a - m]
    ratio = w.together(rec.A / dlmf[0])
    assert w.together(rec.B - ratio * dlmf[1]) == 0 and w.together(rec.C - ratio * dlmf[2]) == 0


def _naive_forward(rec, y0, y1, N):
    ys = [y0, y1]
    for k in range(1, N):
        A, B, C = (mpv(x) for x in rec.coefficients_at(k))
        ys.append(-(B * ys[-1] + C * ys[-2]) / A)
    return ys[N]


def test_minimal_solution_needs_backward_recurrence_hge_12_5():
    """y(n) = 2F1(1/3, 1/2; 3/4 + n; 1/10): the characteristic roots are 1 and (z - 1)/z = -9, so the
    wanted solution (-> 1) is minimal and forward recurrence loses ~114 digits over 120 steps."""
    G = hyper_family([R(1, 3), R(1, 2)], [R(3, 4)], z)
    rec = hyper_shift_recurrence(G, (0, 0, 1)).substitute({z: R(1, 10)})
    an = analyse_recurrence(rec)
    assert an.decided and an.minimal is not None
    assert sorted(round(abs(complex(t))) for t, _, _ in an.roots) == [1, 9]
    N = 120
    mp.mp.dps = 50
    y0 = mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(1) / 10)
    y1 = mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(7) / 4, mp.mpf(1) / 10)
    with mp.workdps(300):
        ref = mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(3) / 4 + N, mp.mpf(1) / 10)
    naive = _naive_forward(rec, y0, y1, N)
    assert abs(naive - ref) / abs(ref) > 1           # all digits lost
    res = propagate_recurrence(rec, {0: y0, 1: y1}, N, digits=50)
    assert res.method == "olver"
    assert res.condition > 1e100
    assert abs(res.value - ref) / abs(ref) < mp.mpf(10) ** -48
    assert res.crosscheck < mp.mpf(10) ** -45         # Miller agrees
    # one anchor suffices once the solution is declared minimal
    res1 = propagate_recurrence(rec, {0: y0}, N, digits=50, solution="minimal")
    assert abs(res1.value - ref) / abs(ref) < mp.mpf(10) ** -48
    assert "olver" in res.explain()


def test_dominant_solution_goes_forward():
    G = hyper_family([R(1, 3), R(1, 2)], [R(3, 4)], z)
    res = hyper_shift_evaluate(G, (1, 0, 0), 60, z=R(1, 2), digits=40)
    assert res.method == "forward"
    with mp.workdps(80):
        ref = mp.hyp2f1(mp.mpf(1) / 3 + 60, mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(1) / 2)
    assert abs(res.value - ref) / abs(ref) < mp.mpf(10) ** -38
    # backward in a (negative direction) uses the reflected recurrence
    res = hyper_shift_evaluate(G, (1, 0, 0), -30, z=R(1, 2), digits=40)
    with mp.workdps(80):
        ref = mp.hyp2f1(mp.mpf(1) / 3 - 30, mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(1) / 2)
    assert abs(res.value - ref) / abs(ref) < mp.mpf(10) ** -35


def test_recurrence_statuses():
    G = hyper_family([R(1, 3), R(1, 2)], [R(3, 4)], z)
    rec = hyper_shift_recurrence(G, (1, 0, 0)).substitute({z: R(1, 2)})
    with pytest.raises(InsufficientBoundaryData):
        propagate_recurrence(rec, {0: mp.mpf(1)}, 10)
    # equal growth: y(n+1) - 2 y(n) + y(n-1) = 0 (roots 1, 1 to all orders): undecided
    m = w.symbol("m")
    flat = ThreeTermRecurrence(w.number(1), w.number(-2), w.number(1), m)
    an = analyse_recurrence(flat)
    assert not an.decided
    with pytest.raises(NoStableRecurrence):
        propagate_recurrence(flat, {0: mp.mpf(1), 1: mp.mpf(1)}, 50, max_loss=-1)
    res = propagate_recurrence(flat, {0: mp.mpf(1), 1: mp.mpf(2)}, 50)     # y(n) = n + 1, neutral
    assert abs(res.value - 51) < 1e-25

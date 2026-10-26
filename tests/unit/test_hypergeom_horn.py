"""HG5: multivariate Horn series (Appell F1-F4, Lauricella F_D): annihilators, Groebner bases, Pfaffian systems with
the integrability check, singular loci, convergence regions, certified values and path transport, monodromy,
resonance diagnostics (docs/plan-hypergeometric.md HG5; HGE-1 §9, §12.6, H-B13..H-B15)."""

from fractions import Fraction as Fr

import mpmath as mp
import pytest

from wolfsymb import api
from wolfsymb.errors import BranchRequired, NoCertifiedMethod, ParameterPole, UnsupportedDomainError
from wolfsymb.hypergeom import horn, multi
from wolfsymb.hypergeom.continuation import BallMatrix, CBall, QQi

R = api.rational
A, B1, B2, C = R(1, 3), R(1, 2), R(2, 7), R(5, 4)


def mpq(v):
    q = multi.qqi(v)
    return mp.mpc(mp.mpf(q.re.numerator) / q.re.denominator, mp.mpf(q.im.numerator) / q.im.denominator)


def arb(expr, digits=80):
    b = api.evaluate(expr, backend="arb", digits=digits)
    mp.mp.dps = digits + 20
    return mp.mpc(mp.mpf(b.real), mp.mpf(b.imag) if b.imag not in ("", "0") else 0)


def f21(a, b, c, z, digits=80):
    return arb(api.hypergeometric2F1(a, b, c, z), digits)


@pytest.fixture(scope="module")
def F1():
    return horn.appell_f1(A, B1, B2, C)


# ---------------------------------------------------------------------------------------------- symbolic layer


def test_ranks_and_standard_monomials():
    assert horn.appell_f1().rank == 3
    assert horn.appell_f2().rank == 4
    assert horn.appell_f3().rank == 4
    assert horn.appell_f4().rank == 4
    assert horn.lauricella_fd(d=3).rank == 4
    assert horn.appell_f1().standard_monomials() == [(0, 0), (0, 1), (1, 0)]


def test_generic_constructor_matches_appell_f1():
    m, n, x, y, a, b1, b2, c = api.symbols("m n x y a b1 b2 c")
    H = horn.horn_series([m, n], [x, y], {m: (a + m + n) * (b1 + m) / ((c + m + n) * (m + 1)),
                                          n: (a + m + n) * (b2 + n) / ((c + m + n) * (n + 1))})
    assert H.rank == 3
    num, den, kappa = H.pochhammer()
    assert sorted(e for _, e in num) == [(0, 1), (1, 0), (1, 1)]
    assert sorted(e for _, e in den) == [(0, 1), (1, 0), (1, 1)]
    assert all(k == 1 for k in kappa)
    assert H.coefficient((1, 1)) == api.together(a * (a + 1) * b1 * b2 / (c * (c + 1)))
    with pytest.raises(UnsupportedDomainError):   # no factor (n + 1): the Horn operator would not kill F
        horn.horn_series([m, n], [x, y], {m: (a + m) / (c + m), n: (a + n) / ((c + n) * (n + 1))})


def test_operators_annihilate_the_series():
    for fn in (horn.appell_f1, horn.appell_f2, horn.appell_f4):
        H = fn()
        assert all(L.on_series(H.coefficient, 5) for L in H.annihilators())
        assert all(g.on_series(H.coefficient, 5) for g in H.groebner())
    H = horn.appell_f1()
    bad = horn.ThetaOp({**H.groebner()[0].terms, (0, 0): api.number(1)}, H.variables)
    assert not bad.on_series(H.coefficient, 4)


def test_integrability_and_its_sign_convention():
    for fn in (horn.appell_f1, horn.appell_f2, horn.appell_f3, horn.appell_f4):
        S = fn().pfaffian()
        assert S.integrability()                           # d_i A_j - d_j A_i - [A_i, A_j] = 0
    for fn in (horn.appell_f2, horn.appell_f3, horn.appell_f4):
        assert not fn().pfaffian().integrability(sign=+1)  # the opposite convention fails
    # for F1 in the theta-basis A_x and A_y commute, so both conventions hold there
    S = horn.appell_f1().pfaffian()
    P, Q = horn._mat_mul(S.A[0], S.A[1]), horn._mat_mul(S.A[1], S.A[0])
    assert all(api.together(P[i][j] - Q[i][j]) == 0 for i in range(3) for j in range(3))
    assert horn.lauricella_fd(d=3).pfaffian().integrability()


def test_singular_loci():
    t = lambda H: sorted(api.to_text(f) for f in H.pfaffian().singular_locus())
    assert t(horn.appell_f1()) == sorted(["x", "y", "x - 1", "y - 1", "x - y"])
    assert t(horn.appell_f2()) == sorted(["x", "y", "x - 1", "y - 1", "x + y - 1"])
    assert t(horn.appell_f3()) == sorted(["x", "y", "x - 1", "y - 1", "x * y - x - y"])
    loc4 = t(horn.appell_f4())
    assert "x" in loc4 and "y" in loc4 and len(loc4) == 3
    x, y = api.symbols("x y")
    conic = [f for f in horn.appell_f4().pfaffian().singular_locus() if f not in (x, y)][0]
    assert api.expand(conic - ((1 - x - y) ** 2 - 4 * x * y)) == 0


def test_convergence_regions_horn_theorem():
    f1, f2, f4 = horn.appell_f1(), horn.appell_f2(), horn.appell_f4()
    assert f1.in_convergence_region((0.9, -0.95)) is True
    assert f1.in_convergence_region((1.05, 0.1)) is False
    assert f2.in_convergence_region((0.4, 0.5)) is True
    assert f2.in_convergence_region((0.6, 0.5)) is False
    assert f4.in_convergence_region((0.2, 0.2)) is True       # sqrt(.2) + sqrt(.2) = 0.894
    assert f4.in_convergence_region((0.3, 0.2)) is True       # 0.548 + 0.447 = 0.995
    assert f4.in_convergence_region((0.3, 0.25)) is False     # 0.548 + 0.5 > 1
    assert f4.in_convergence_region((0.0, 0.9)) is True


def test_gauge_change_conjugates_transport(F1):
    S = F1.pfaffian().substitute({api.symbol("a"): A, api.symbol("b1"): B1, api.symbol("b2"): B2,
                                  api.symbol("c"): C})
    x, y = S.variables
    G = [[1, 0, 0], [0, 1 / y, 0], [0, 0, 1 / x]]           # (F, theta_y F, theta_x F) -> (F, F_y, F_x)
    Sg = S.gauge(G)
    assert Sg.integrability()
    P0, P1 = (QQi(Fr(1, 4)), QQi(Fr(1, 8))), (QQi(-2, Fr(1, 2)), QQi(Fr(-1, 2), Fr(1, 3)))   # avoids x = 0, y = 0, x = y
    T = BallMatrix.from_core(multi.NumericSystem(S).transport([P0, P1], None, 30))
    Tg = BallMatrix.from_core(multi.NumericSystem(Sg).transport([P0, P1], None, 30))
    def gm(p):
        return BallMatrix(3, 3, [CBall.exact(v) for v in (1, 0, 0, 0, QQi(1) / p[1], 0, 0, 0, QQi(1) / p[0])])
    ginv0 = BallMatrix(3, 3, [CBall.exact(v) for v in (1, 0, 0, 0, P0[1], 0, 0, 0, P0[0])])
    assert Tg.overlaps(gm(P1) @ T @ ginv0)


# ---------------------------------------------------------------------------------------------- values in the series region


@pytest.mark.parametrize("name,args,pt", [
    ("f1", (A, B1, B2, C), (Fr(1, 10), Fr(-1, 20))),
    ("f2", (R(2, 3), B1, B2, C, R(7, 3)), (Fr(1, 10), Fr(1, 20))),
    ("f3", (A, R(3, 5), B1, B2, C), (Fr(1, 12), Fr(-1, 10))),
    ("f4", (A, R(2, 5), C, R(7, 3)), (Fr(1, 40), Fr(1, 50))),
])
def test_values_inside_vs_mpmath(name, args, pt):
    H = getattr(horn, "appell_" + name)(*args)
    r = multi.multi_eval(H, pt, digits=50)
    mp.mp.dps = 70
    ref = getattr(mp, "appell" + name)(*[mpq(a) for a in args], *[mpq(c) for c in pt])
    assert r.ball.agrees(ref, 48)
    assert r.trust == "numerically_enclosed"


def test_series_vector_theta_derivatives(F1):
    # theta_x F = x dF/dx: compare with a central difference of mpmath's F1
    Y = multi.series_vector(F1, (Fr(1, 10), Fr(1, 20)), 40)
    mp.mp.dps = 50
    f = lambda x: mp.appellf1(mp.mpf(1) / 3, 0.5, mp.mpf(2) / 7, 1.25, x, mp.mpf(1) / 20)
    ref = mp.mpf(1) / 10 * mp.diff(f, mp.mpf(1) / 10)
    assert Y[2].agrees(ref, 30)


# ---------------------------------------------------------------------------------------------- the F1 -> 2F1 gates (HGE-1 §12.6)


@pytest.mark.parametrize("pt,ref", [
    ((Fr(1, 2), 0), lambda: f21(A, B1, C, R(1, 2))),
    ((Fr(-3), 0), lambda: f21(A, B1, C, R(-3))),                 # outside the series region
    (((2, 1), 0), lambda: f21(A, B1, C, 2 + api.I)),             # complex, beyond |x| = 1
    ((0, Fr(-5, 2)), lambda: f21(A, B2, C, R(-5, 2))),
    ((Fr(1, 3), Fr(1, 3)), lambda: f21(A, B1 + B2, C, R(1, 3))),
    ((Fr(-4), Fr(-4)), lambda: f21(A, B1 + B2, C, R(-4))),
    (((2, 1), (2, 1)), lambda: f21(A, B1 + B2, C, 2 + api.I)),
])
def test_f1_reductions_to_2f1_60_digits(F1, pt, ref):
    r = multi.multi_eval(F1, pt, digits=60)
    assert r.ball.agrees(ref(), 60)
    assert any("residue condition R Y = 0 holds" in s for s in r.plan.steps)


def test_f1_near_the_diagonal_by_2d_transport(F1):
    ref = f21(A, B1 + B2, C, R(-2))
    for k in (3, 6):
        d = Fr(1, 10 ** k)
        r = multi.multi_eval(F1, (Fr(-2), Fr(-2) + d), digits=30)
        assert abs(r.ball.to_mpc() - ref) < 10 * float(d)


def test_special_parameter_reductions_by_2d_transport():
    """Genuine two-variable transport outside the series regions against 2F1 oracles (Arb):
    F1(a; b1, b2; b1 + b2; x, y) = (1-y)^(-a) 2F1(a, b1; b1 + b2; (x-y)/(1-y))           (DLMF 16.16.1)
    F2(a; b1, b2; b1, c2; x, y)  = (1-x)^(-a) 2F1(a, b2; c2; y/(1-x))
    F3(a, c-a, b, c-b; c; x, y)   = (1-y)^(a+b-c) 2F1(a, b; c; x + y - x y)
    F4(a, b; c, a+b-c+1; X(1-Y), Y(1-X)) = 2F1(a, b; c; X) 2F1(a, b; a+b-c+1; Y)      (Bailey)."""
    x, y = R(-2), R(-3, 2)
    H = horn.appell_f1(A, B1, B2, B1 + B2)
    ref = arb((1 - y) ** (-A) * api.hypergeometric2F1(A, B1, B1 + B2, (x - y) / (1 - y)))
    assert multi.multi_eval(H, (Fr(-2), Fr(-3, 2)), digits=60).ball.agrees(ref, 58)
    xc, yc = R(1, 2) + api.I, R(-1, 3)
    ref = arb((1 - yc) ** (-A) * api.hypergeometric2F1(A, B1, B1 + B2, (xc - yc) / (1 - yc)))
    assert multi.multi_eval(H, ((Fr(1, 2), 1), Fr(-1, 3)), digits=60).ball.agrees(ref, 58)

    a2, c2 = R(2, 3), R(7, 4)
    H = horn.appell_f2(a2, B1, B2, B1, c2)
    x, y = R(-3, 2), R(1, 2)
    ref = arb((1 - x) ** (-a2) * api.hypergeometric2F1(a2, B2, c2, y / (1 - x)))
    assert multi.multi_eval(H, (Fr(-3, 2), Fr(1, 2)), digits=60).ball.agrees(ref, 58)

    a, b, c = R(1, 3), R(2, 5), R(7, 4)
    H = horn.appell_f3(a, c - a, b, c - b, c)
    x, y = R(-2), R(-3, 2)
    ref = arb((1 - y) ** (a + b - c) * api.hypergeometric2F1(a, b, c, x + y - x * y))
    assert multi.multi_eval(H, (Fr(-2), Fr(-3, 2)), digits=60).ball.agrees(ref, 58)

    a, b, c = R(1, 3), R(2, 5), R(3, 4)
    H = horn.appell_f4(a, b, c, a + b - c + 1)
    X, Y = R(-1, 2), R(-1, 3)
    ref = f21(a, b, c, X) * f21(a, b, a + b - c + 1, Y)
    pt = (Fr(-1, 2) * Fr(4, 3), Fr(-1, 3) * Fr(3, 2))         # (-2/3, -1/2): outside sqrt|x| + sqrt|y| < 1
    assert not horn.appell_f4().in_convergence_region(pt)
    assert multi.multi_eval(H, pt, digits=60).ball.agrees(ref, 58)


def test_lauricella_fd_three_variables():
    # b3 = 0: F_D(a; b1, b2, 0; c; x, y, w) = F1(a; b1, b2; c; x, y) for every w (three-variable transport)
    H = horn.lauricella_fd(A, [B1, B2, 0], C)
    r = multi.multi_eval(H, (Fr(-2), Fr(-3, 2), Fr(1, 5)), digits=40)
    mp.mp.dps = 60
    assert r.ball.agrees(mp.appellf1(mpq(A), mpq(B1), mpq(B2), mpq(C), -2, mpq(Fr(-3, 2))), 38)


# ---------------------------------------------------------------------------------------------- H-B13 / H-B15


def test_hyperprecision_f2_values_hb15():
    """Banik-Bera, HyperPrecision (arXiv:2605.30216, Table 2, epsilon^0 coefficients printed to 15 digits):
    F2(6/5, 7/6, 3/2; -1/2, -2/7; x, y) at real points outside |x| + |y| < 1."""
    H = horn.appell_f2(R(6, 5), R(7, 6), R(3, 2), R(-1, 2), R(-2, 7))
    for pt, ref in [((Fr(-13, 11), Fr(4, 9)), "9.15734059903726"), ((Fr(-9, 4), Fr(-11, 6)), "0.792005709611611"),
                    ((Fr(1, 6), Fr(-6)), "0.0429676545922663")]:
        r = multi.multi_eval(H, pt, digits=30)
        assert r.ball.radius < 1e-25
        assert abs(r.ball.to_mpc() - mp.mpf(ref)) < mp.mpf(10) ** (-14) * abs(mp.mpf(ref))


def test_bezuglov_f3_sheets_hb15():
    """Bezuglov-Kniehl-Onishchenko-Veretin (Nucl. Phys. B 1030 (2026) 117627, eq. 6.38): F3(1, 1/2; 1/3, 1/4; 1/5;
    2-i, 3+i) along paths x = (2-i)t, y = (3+i)t. The straight (radial) path gives their P2 (= Maple), a ccw loop
    around the point t = (3-i)/10 (y = 1) gives P1 (= Mathematica), a cw loop around t = (2+i)/5 (x = 1) gives P3;
    a loop around the conic xy - x - y = 0 changes the winding but not F (F is analytic there on this sheet)."""
    from wolfsymb.hypergeom.continuation import ContinuationPath
    H = horn.appell_f3(1, R(1, 2), R(1, 3), R(1, 4), R(1, 5))
    v = (QQi(2, -1), QQi(3, 1))
    pt = lambda t: (v[0] * t, v[1] * t)
    p2 = multi.multi_eval(H, ((2, -1), (3, 1)), digits=20)
    assert abs(p2.ball.to_mpc() - mp.mpc("-1.8122092", "0.3425970")) < 1e-6
    g0 = multi.multi_germ(H, pt(QQi(Fr(1, 16))), digits=20)

    def via(tk, orient):
        lp = ContinuationPath.loop(tk, QQi(Fr(1, 16)), radius=Fr(1, 20), orientation=orient, vertices=12).points
        return multi.multi_continue(g0, [pt(t) for t in lp + [QQi(1)]], digits=20)

    p1 = via(QQi(Fr(3, 10), Fr(-1, 10)), "ccw")
    assert abs(p1.value.to_mpc() - mp.mpc("-3.7786647", "3.9434886")) < 1e-6
    p3 = via(QQi(Fr(2, 5), Fr(1, 5)), "cw")
    assert abs(p3.value.to_mpc() - mp.mpc("0.6413959", "-5.5001748")) < 1e-6
    pc = via(QQi(Fr(7, 10), Fr(1, 10)), "ccw")
    assert pc.value.overlaps(p2.ball)
    assert not pc.same_class(p2.germ)
    assert abs(pc.winding["x * y - x - y"] - p2.germ.winding["x * y - x - y"] - 1) < 1e-9


# ---------------------------------------------------------------------------------------------- paths, sheets, monodromy (H-B14)


def test_homotopic_paths_agree_non_homotopic_differ(F1):
    base = (Fr(1, 2), Fr(1, 4))
    above = multi.multi_continue(F1, [base, ((1, Fr(1, 2)), Fr(1, 4)), (Fr(3, 2), Fr(1, 4))], digits=40)
    above2 = multi.multi_continue(F1, [base, ((Fr(1, 2), 1), Fr(1, 4)), ((Fr(3, 2), 1), Fr(1, 4)),
                                       (Fr(3, 2), Fr(1, 4))], digits=40)
    below = multi.multi_continue(F1, [base, ((1, Fr(-1, 2)), Fr(1, 4)), (Fr(3, 2), Fr(1, 4))], digits=40)
    assert above.same_class(above2) and above.value.overlaps(above2.value)
    assert above.value.radius < 1e-35
    assert not above.same_class(below)
    assert not above.value.overlaps(below.value)
    # passing above x = 1 turns arg(x - 1) by -pi, below by +pi: the classes differ by one loop around x = 1
    assert abs(above.winding["x - 1"] + 0.5) < 1e-9 and abs(below.winding["x - 1"] - 0.5) < 1e-9
    # the conjugate pair: real parameters, conjugate paths
    assert above.value.overlaps(below.value.conjugate())


def test_f1_monodromy_around_x_equals_1(F1):
    m = multi.multi_monodromy(F1, multi.multi_loop((Fr(1, 2), Fr(1, 4)), 0, 1, vertices=16), digits=30)
    assert abs(m.winding["x - 1"] - 1) < 1e-9 and abs(m.winding["x - y"]) < 1e-9
    M = m.matrix
    mp.mp.dps = 40
    mm = mp.matrix([[M[i, j].to_mpc(40) for j in range(3)] for i in range(3)])
    ev = sorted(mp.eig(mm)[0], key=lambda z: abs(z - 1))
    lam = mp.exp(2j * mp.pi * (mpq(C) - mpq(A) - mpq(B1)))       # local exponent c - a - b1 along x = 1
    assert abs(ev[0] - 1) < 1e-20 and abs(ev[1] - 1) < 1e-20 and abs(ev[2] - lam) < 1e-20
    # M - I has rank one (a pseudo-reflection): every 2x2 minor contains 0
    D = [[M[i, j] - (1 if i == j else 0) for j in range(3)] for i in range(3)]
    for (i, k) in ((0, 1), (0, 2), (1, 2)):
        for (j, l) in ((0, 1), (0, 2), (1, 2)):
            assert (D[i][j] * D[k][l] - D[i][l] * D[k][j]).contains_zero()
    assert not m.after.overlaps(m.before)


def test_f2_and_f4_complex_loops_hb14():
    a, b1, b2, c1, c2 = R(1, 3), R(2, 5), R(1, 7), R(3, 4), R(5, 3)
    H = horn.appell_f2(a, b1, b2, c1, c2)
    m = multi.multi_monodromy(H, multi.multi_loop((Fr(1, 4), Fr(1, 4)), 0, Fr(3, 4), radius=Fr(1, 8)), digits=30)
    assert abs(m.winding["x + y - 1"] - 1) < 1e-9 and abs(m.winding["x - 1"]) < 1e-9
    mp.mp.dps = 40
    det = mp.det(mp.matrix([[m.matrix[i, j].to_mpc(40) for j in range(4)] for i in range(4)]))
    assert abs(det - mp.exp(2j * mp.pi * (mpq(c1 + c2 - a - b1 - b2)))) < 1e-20
    H4 = horn.appell_f4(R(1, 3), R(2, 5), R(3, 4), R(5, 3))
    m4 = multi.multi_monodromy(H4, multi.multi_loop((Fr(1, 16), Fr(1, 16)), 0, Fr(9, 16), radius=Fr(1, 8)),
                               digits=30)
    det4 = mp.det(mp.matrix([[m4.matrix[i, j].to_mpc(40) for j in range(4)] for i in range(4)]))
    assert abs(det4 - mp.exp(2j * mp.pi * (mpq(R(3, 4) + R(5, 3) - R(1, 3) - R(2, 5)) - mp.mpf(1) / 2))) < 1e-20


def test_crossing_the_locus_is_refused(F1):
    base = (Fr(1, 2), Fr(1, 4))
    with pytest.raises(UnsupportedDomainError):
        multi.multi_continue(F1, [base, (Fr(3, 2), Fr(1, 4))], digits=20)     # through x = 1
    with pytest.raises(UnsupportedDomainError):
        multi.multi_transport(F1, [(Fr(-1), Fr(1, 3)), (Fr(1, 2), Fr(1, 3))])  # through x = 0 and x = y
    with pytest.raises(BranchRequired):
        multi.multi_eval(F1, (Fr(2), Fr(1, 4)))                             # on the cut x > 1
    # on x = 1 (not through 0): the limit (exponent c - a - b1 = 5/12 > 0), Gauss's sum termwise
    r = multi.multi_eval(F1, (Fr(1), Fr(1, 4)), digits=30)
    G = api.gamma
    ref = arb(G(C) * G(C - A - B1) / (G(C - A) * G(C - B1)) * api.hypergeometric2F1(A, B2, C - B1, R(1, 4)), 60)
    assert r.ball.agrees(ref, 28)
    with pytest.raises(NoCertifiedMethod):                                  # exponent c - a - b1 = -1/12 < 0
        multi.multi_eval(horn.appell_f1(A, B1, B2, R(3, 4)), (Fr(1), Fr(1, 4)), digits=20)


# ---------------------------------------------------------------------------------------------- resonance, errors


def test_rank_at_and_resonant_locus():
    H = horn.appell_f1()
    a, b1, b2, c = api.symbols("a b1 b2 c")
    assert H.rank_at({a: 1, b1: R(1, 2), b2: R(1, 3), c: R(7, 4)}) == 3
    assert H.rank_at({a: R(2, 3), b1: R(1, 2), b2: R(1, 3), c: R(2, 3)}) == 1   # a = c: (1-x)^-b1 (1-y)^-b2
    # c = a + 1: the two Horn operators no longer generate a holonomic ideal (the generic basis divided by
    # a - c + 1); the generic rank-3 Pfaffian system still holds for F there (its matrices stay finite)
    rl = H.resonant_locus()
    assert [api.to_text(d) for d in rl["groebner_divisor"]] == ["a - c + 1"]
    assert H.rank_at({a: 1, b1: R(1, 2), b2: R(1, 3), c: 2}) is None
    r = multi.multi_eval(horn.appell_f1(1, B1, B2, 2), (Fr(-2), Fr(-3, 2)), digits=30)
    mp.mp.dps = 50
    assert r.ball.agrees(mp.appellf1(1, mpq(B1), mpq(B2), 2, -2, mpq(Fr(-3, 2))), 28)
    conds = rl["conditions"]
    def has(e):
        return any(api.together(c0 - e) == 0 or api.together(c0 + e) == 0 or
                   api.free_symbols(api.together(c0 - e)) == set() or api.free_symbols(api.together(c0 + e)) == set()
                   for c0 in conds)
    assert has(c - a - b1) and has(c - a - b2) and has(b1 + b2) and has(c - b1) and has(c - b2)
    ex = H.local_exponents()
    x = api.symbol("x")
    assert api.number(0) in ex[x]


def test_errors_parameter_pole_and_missing_values():
    with pytest.raises(ParameterPole):
        multi.multi_eval(horn.appell_f1(A, B1, B2, -2), (Fr(1, 10), Fr(1, 20)))
    with pytest.raises(UnsupportedDomainError):
        multi.multi_eval(horn.appell_f1(), (Fr(1, 10), Fr(1, 20)))   # symbolic parameters

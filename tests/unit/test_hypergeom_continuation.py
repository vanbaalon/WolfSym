"""HG3 (HG-08, HG-09): certified holonomic continuation, germs with path classes, connection and monodromy
matrices, the 2F1 transformation graph (docs/plan-hypergeometric.md; HGE-1 §8, §12.4, §12.7)."""

import json
from fractions import Fraction as Fr
from pathlib import Path

import mpmath
import pytest

from wolfsymb import I, hypergeometric1F1, hypergeometric2F1, hypergeometricPFQ, hypergeometricU, parse, rational, symbol
from wolfsymb.errors import NoCertifiedMethod, ParameterPole, ResonanceNeedsLimit, UnsupportedDomainError
from wolfsymb.hypergeom import (ContinuationPath, Germ, LinearODE, connection_matrix, hyper_connection_matrix,
                                hyper_continue, hyper_germ, hyper_monodromy, hyper_transform, hyper_transformations,
                                monodromy_matrix, transition_matrix)
from wolfsymb.hypergeom.continuation import CBall, HyperSpec, Infinity, arb_jet, hyper_system, path_word, qqi
from wolfsymb.hypergeom.transform import TRANSFORMATIONS, choose_2f1_representation, hyper_2f1_transform_eval

z = symbol("z")
FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "hypergeom" / "reference.json"


def mp(x, dps=120):
    with mpmath.workdps(dps):
        return mpmath.mpc(x)


# ---------------------------------------------------------------------------------------------- golden tests

def test_monodromy_golden_2f1_1_1_2():
    """HGE-1 §8.3 / §12.4: 2F1(1,1;2;z) = -log(1-z)/z; one ccw loop around z = 1 from z0 = 1/2 changes the
    value by -2 pi i / z0, to 90 digits, by numerical ODE transport (not a principal-branch evaluator)."""
    z0 = rational(1, 2)
    F = hypergeometric2F1(1, 1, 2, z)
    g = hyper_germ(F, at=z0, branch="principal", digits=100)
    loop = ContinuationPath.circle(centre=1, through=z0, orientation="ccw")
    g1 = hyper_continue(g, path=loop, digits=100)
    with mpmath.workdps(130):
        expected = -2 * mpmath.pi * 1j / mpmath.mpf(0.5)
        assert (g1.value - g.value).agrees(expected, 90)
        assert g.value.agrees(2 * mpmath.log(2), 95)          # -log(1/2)/(1/2)
    # endpoints coincide, germs do not
    assert g1.point == g.point
    assert g1.sheet != g.sheet
    assert g1 != g
    assert g.sheet.principal and not g1.sheet.principal
    # two loops: -4 pi i / z0; the inverse loop: +2 pi i / z0
    g2 = hyper_continue(g1, loop, digits=40)
    gm = hyper_continue(g, loop.reversed(), digits=40)
    with mpmath.workdps(60):
        assert (g2.value - g.value).agrees(-4 * mpmath.pi * 1j / mpmath.mpf(0.5), 35)
        assert (gm.value - g.value).agrees(2 * mpmath.pi * 1j / mpmath.mpf(0.5), 35)
    # a loop that goes around and back is homotopically trivial: same sheet, same value
    back = hyper_continue(g1, loop.reversed(), digits=40)
    assert back == g and back.value.overlaps(g.value)


def test_above_below_cut_conjugate():
    """HGE-1 §12.4: crossing the cut above vs below z = 2 gives conjugate values for real parameters. "Passing
    above 1" is the explicit path start -> 1 + i/2 -> 2 (below: 1 - i/2)."""
    a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)
    F = hypergeometric2F1(a, b, c, z)
    up_path = ContinuationPath.to(2, start=rational(1, 2), passing="above_1")
    lo_path = ContinuationPath.to(2, start=rational(1, 2), passing="below_1")
    assert up_path.points[1] == qqi(1 + I / 2) and lo_path.points[1] == qqi(1 - I / 2)
    upper = hyper_continue(F, path=up_path, digits=40)
    lower = hyper_continue(F, path=lo_path, digits=40)
    assert upper.value.overlaps(lower.value.conjugate())
    assert not upper.value.overlaps(lower.value)
    assert upper.sheet != lower.sheet
    # the principal value on the cut is the limit from below (Mathematica): the "below" germ
    principal = hyper_germ(F, at=2, digits=40)
    assert principal == lower and principal != upper
    assert principal.value.agrees(arb_jet(F, 2, 1, 50)[0], 38)
    # 2F1(1,1;2;2) = -log(-1)/2 = -i pi/2 below the cut
    g = hyper_germ(hypergeometric2F1(1, 1, 2, z), at=2, digits=40)
    with mpmath.workdps(60):
        assert g.value.agrees(-1j * mpmath.pi / 2, 38)


@pytest.mark.parametrize("zv", [10 * I, rational(3, 5) + rational(4, 5) * I, -10 + I / 3, 1 + I / 1000,
                                rational(999, 1000), rational(1001, 1000) - I / 10**6, 7 - 7 * I, 10, -10,
                                rational(1, 2) + rational(866, 1000) * I, rational(-9, 2) + rational(87, 10) * I])
def test_remote_2f1_transport_vs_arb_80_digits(zv):
    """2F1 at remote complex z (|z| up to 10, near the unit circle and near z = 1) by Frobenius + Taylor transport
    from the series at 0 agrees with Arb's acb_hypgeom_2f1 to 80 digits."""
    a, b, c = rational(1, 3), rational(-2, 7) + I / 2, rational(5, 4)
    F = hypergeometric2F1(a, b, c, z)
    g = hyper_germ(F, at=zv, digits=80)
    ref = arb_jet(F, zv, 2, 100)
    assert g.value.agrees(ref[0], 80)
    assert g.derivative(1).agrees(ref[1], 78)
    assert g.trust == "numerically_enclosed"


def test_fixtures_mathematica_principal_values():
    """Principal germs agree with the HG-01 Mathematica corpus (50-digit values) on the cut, off the cut, near
    z = 1, for integer parameter differences, and for U on its cut."""
    data = json.loads(FIXTURES.read_text())
    cats = {"2F1 |z|>1 off the cut", "2F1 on the cut z>1", "2F1 near z=1", "2F1 integer parameter differences",
            "U complex z", "U on the cut z<0", "3F2 |z|<1"}
    n = 0
    for p in data["points"]:
        if p["category"] not in cats or p.get("expect") or "value" not in p:
            continue
        e = parse(p["input"])
        g = hyper_germ(e, digits=45)
        with mpmath.workdps(60):
            ref = mpmath.mpc(mpmath.mpf(p["value"]["re"]), mpmath.mpf(p["value"]["im"]))
            digits = int(min(40, p.get("mathematica_precision", 50) - 6))
            assert g.value.agrees(ref, digits), (p["id"], p["input"], str(g.value))
        n += 1
    assert n > 60


def test_3f2_outside_unit_disk():
    """q+1Fq for |z| >= 1 (NoCertifiedMethod for the plain Arb evaluator) by continuation; checked against
    mpmath's (non-certified) hyp3f2 continuation and by a path-independence check."""
    F = hypergeometricPFQ([rational(1, 2), rational(1, 3), rational(1, 5)], [rational(7, 4), rational(3, 2)], z)
    g = hyper_germ(F, at=-3 + 2 * I, digits=30)
    with mpmath.workdps(40):
        ref = mpmath.hyp3f2(mpmath.mpf(1) / 2, mpmath.mpf(1) / 3, mpmath.mpf(1) / 5, mpmath.mpf(7) / 4,
                            mpmath.mpf(3) / 2, mpmath.mpc(-3, 2))
        assert g.value.agrees(ref, 28)
    # another path in the same homotopy class gives the same germ and value
    h = hyper_continue(F, ContinuationPath([0, -I, -3 - I, -3 + 2 * I]), digits=30)
    assert h == g and h.value.overlaps(g.value)


# ---------------------------------------------------------------------------------------------- paths and words

def test_path_words_and_homotopy():
    sing = [0, 1]
    up = ContinuationPath.to(2, start=rational(1, 2), passing="above_1")
    lo = ContinuationPath.to(2, start=rational(1, 2), passing="below_1")
    assert path_word(lo.points, sing) == ()
    assert path_word(up.points, sing) == ((1, -1),)
    loop = ContinuationPath.circle(centre=1, through=rational(1, 2))
    assert loop.word(sing) == ((1, 1),)
    assert loop.reversed().word(sing) == ((1, -1),)
    assert (loop + loop.reversed()).word(sing) == ()
    with pytest.raises(UnsupportedDomainError):
        ContinuationPath([0, 2]).word(sing)                       # through z = 1
    # a lasso and the circle through the base point are homotopic
    lasso = ContinuationPath.loop(1, rational(1, 2), radius=rational(1, 4))
    assert lasso.word(sing) == loop.word(sing)
    assert ContinuationPath.loop("infinity", rational(1, 2) + I / 2).word(sing) == ((1, -1), (0, -1))


def test_path_ending_at_singular_point_is_refused():
    with pytest.raises(UnsupportedDomainError):
        hyper_germ(hypergeometric2F1(rational(1, 3), rational(1, 5), rational(7, 3), z), at=1)


# ---------------------------------------------------------------------------------------------- general ODEs

def test_transition_matrix_harmonic_oscillator():
    """y'' + y = 0: T(0 -> x) = [[cos x, sin x], [-sin x, cos x]], also along a detour (no singularities)."""
    ode = LinearODE([[1], [], [1]])
    T = transition_matrix(ode, [0, 3], digits=50)
    with mpmath.workdps(60):
        assert T[0, 0].agrees(mpmath.cos(3), 48) and T[0, 1].agrees(mpmath.sin(3), 48)
        assert T[1, 0].agrees(-mpmath.sin(3), 48) and T[1, 1].agrees(mpmath.cos(3), 48)
    T2 = transition_matrix(ode, [0, 2 * I, 3 + I, 3], digits=50)
    assert all(T2.entries[k].overlaps(T.entries[k]) for k in range(4))


def test_transition_and_monodromy_of_log():
    """y'' + y'/z = 0 (solutions 1, log z): the loop around 0 adds 2 pi i to log."""
    ode = LinearODE([[], [1], [0, 1]])        # z y'' + y' = 0
    loop = ContinuationPath.circle(centre=0, through=1)
    M = monodromy_matrix(ode, loop, digits=40)
    with mpmath.workdps(50):
        # jets (y, y') at 1: log has jet (0, 1) -> after the loop (2 pi i, 1)
        assert M[0, 1].agrees(2j * mpmath.pi, 38)
        assert M[0, 0].contains(1) or M[0, 0].agrees(1, 38)
    B = ode.local_basis(0)
    assert [str(e) for e, k in B.elements] == ["0", "0"] and [k for _, k in B.elements] == [0, 1]
    Ml = monodromy_matrix(ode, loop, basis=B, digits=40)
    with mpmath.workdps(50):
        assert Ml[0, 1].agrees(2j * mpmath.pi, 38)       # log -> log + 2 pi i * 1


def test_singular_points_of_linear_ode():
    ode = LinearODE([[-1], [2, -3], [0, 1, -1]])
    pts = [qqi(p) for p in ode.singular_points()]
    assert set(pts) == {qqi(0), qqi(1)}


# ---------------------------------------------------------------------------------------------- local bases

def test_local_exponents_and_logs():
    sys1 = hyper_system(hypergeometric2F1(1, 1, 2, z))
    assert sys1.local_basis(0).groups[0][1:] == ([0, 1], [1, 1])          # exponents -1, 0 (integer gap)
    assert sys1.local_basis(1).groups[0][1:] == ([0], [2])                # double exponent 0: a log
    assert sys1.local_basis("infinity").groups[0][1:] == ([0], [2])
    with pytest.raises(NoCertifiedMethod):
        hyper_system(hypergeometric1F1(rational(1, 3), rational(1, 2), z)).local_basis("infinity")


def test_connection_0_to_1_matches_dlmf_15_10_21():
    a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)
    C = hyper_connection_matrix(hypergeometric2F1(a, b, c, z), 0, 1, digits=40)
    sys_ = hyper_system(hypergeometric2F1(a, b, c, z))
    j = sys_.analytic_index(sys_.local_basis(0))
    B1 = sys_.local_basis(1)
    i0, i1 = B1.index(0), B1.index(c - a - b)
    with mpmath.workdps(60):
        A, Bv, Cv = mpmath.mpf(1) / 3, mpmath.mpf(-2) / 7, mpmath.mpf(5) / 4
        A1 = mpmath.gamma(Cv) * mpmath.gamma(Cv - A - Bv) / (mpmath.gamma(Cv - A) * mpmath.gamma(Cv - Bv))
        A2 = mpmath.gamma(Cv) * mpmath.gamma(A + Bv - Cv) / (mpmath.gamma(A) * mpmath.gamma(Bv))
        assert C[i0, j].agrees(A1, 38) and C[i1, j].agrees(A2, 38)


def test_connection_0_to_infinity_matches_dlmf_15_8_2():
    a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)
    F = hypergeometric2F1(a, b, c, z)
    C = hyper_connection_matrix(F, 0, "infinity", digits=40)
    sys_ = hyper_system(F)
    j = sys_.analytic_index(sys_.local_basis(0))
    Binf = sys_.local_basis("infinity")
    with mpmath.workdps(60):
        A, Bv, Cv = mpmath.mpf(1) / 3, mpmath.mpf(-2) / 7, mpmath.mpf(5) / 4
        B1 = mpmath.gamma(Cv) * mpmath.gamma(Bv - A) / (mpmath.gamma(Bv) * mpmath.gamma(Cv - A))
        B2 = mpmath.gamma(Cv) * mpmath.gamma(A - Bv) / (mpmath.gamma(A) * mpmath.gamma(Cv - Bv))
        assert C[Binf.index(a), j].agrees(B1, 38) and C[Binf.index(b), j].agrees(B2, 38)


# ---------------------------------------------------------------------------------------------- monodromy (H-B11)

def test_hb11_monodromy_around_0_1_infinity():
    """Local monodromies are diag(e^(2 pi i lambda)); loops around 0, 1, oo from one base point compose to the
    identity (in the order of the free-group relation g0 g1 g_oo = 1), with words agreeing."""
    a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)
    F = hypergeometric2F1(a, b, c, z)
    for pt, exps in ((0, [1 - c, 0]), (1, [0, c - a - b]), ("infinity", [b, a])):
        M = hyper_monodromy(F, around=pt, basis="local", digits=30)
        B = M.basis
        with mpmath.workdps(40):
            for lam in exps:
                i = B.index(lam)
                q = qqi(lam)
                lv = mpmath.mpf(q.re.numerator) / q.re.denominator
                assert M.matrix[i, i].agrees(mpmath.exp(2j * mpmath.pi * lv), 28)
                for k in range(2):
                    if k != i:
                        assert M.matrix[i, k].contains_zero() and M.matrix[k, i].contains_zero()
    base = rational(1, 2) + I / 2
    M0 = hyper_monodromy(F, around=0, basepoint=base, digits=30)
    M1 = hyper_monodromy(F, around=1, basepoint=base, digits=30)
    Mi = hyper_monodromy(F, around="infinity", basepoint=base, digits=30)
    assert (Mi.matrix @ M1.matrix @ M0.matrix).contains_identity()
    assert not (Mi.matrix @ M0.matrix @ M1.matrix).contains_identity()
    assert M0.word + M1.word + Mi.word == ((0, 1), (1, 1), (1, -1), (0, -1))


def test_monodromy_log_case_2f1_1_1_2():
    """Resonant c - a - b = 0 at z = 1: the local monodromy is unipotent, log(1-z) -> log(1-z) + 2 pi i."""
    M = hyper_monodromy(hypergeometric2F1(1, 1, 2, z), around=1, basis="local", digits=40)
    with mpmath.workdps(50):
        assert M.matrix[0, 0].agrees(1, 38) and M.matrix[1, 1].agrees(1, 38)
        assert M.matrix[0, 1].agrees(2j * mpmath.pi, 38)
        assert M.matrix[1, 0].contains_zero()


# ---------------------------------------------------------------------------------------------- transformations

@pytest.mark.parametrize("zv", [rational(1, 3), -3, rational(9, 10), 5, 10 * I, 2 + I, rational(-1, 2) + 3 * I / 4,
                                rational(11, 10)])
def test_transformation_graph_against_arb(zv):
    """Every edge of the graph that converges at z reproduces Arb's principal value (on the cut: from below)."""
    a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)
    F = hypergeometric2F1(a, b, c, z)
    ref = arb_jet(F, zv, 1, 50)[0]
    used = 0
    for name, T in TRANSFORMATIONS.items():
        w = complex(T.w(complex(qqi(zv))))
        if abs(w) < 0.97:
            v, _ = hyper_2f1_transform_eval(a, b, c, zv, 40, method=name)
            assert v.agrees(ref, 38), name
            used += 1
    assert used >= 1
    v, rep = hyper_2f1_transform_eval(a, b, c, zv, 40)
    assert v.agrees(ref, 38)
    assert rep.method in TRANSFORMATIONS


def test_transformation_choice_and_corner_points():
    a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)
    rep = choose_2f1_representation(a, b, c, rational(11, 10), 30)
    assert rep.method in ("1-z", "1-1/z") and "chosen" in rep.explain()
    corner = rational(1, 2) + rational(866, 1000) * I        # near exp(i pi/3): no series converges fast
    v, rep = hyper_2f1_transform_eval(a, b, c, corner, 30)
    assert rep.method == "transport"
    assert v.agrees(arb_jet(hypergeometric2F1(a, b, c, z), corner, 1, 40)[0], 28)


def test_transformation_branch_actions_and_resonance():
    a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)
    ph = TRANSFORMATIONS["1-z"].branch_action(a, b, c)
    assert str(ph[0]) == "1" and "101/42" in str(ph[1])       # exp(2 pi i (c - a - b)), c - a - b = 101/84
    ph_inf = TRANSFORMATIONS["1/z"].branch_action(a, b, c)    # (-z)^(-a) -> e^(2 pi i a) around oo
    assert "2/3" in str(ph_inf[0])
    names = {t.name for t in hyper_transformations(hypergeometric2F1(1, 1, 2, z))}
    assert "1-z" not in names and "1/z" not in names and "pfaff" in names
    e = hyper_transform(hypergeometric2F1(a, b, c, z), "pfaff")
    assert "hypergeometric2F1" in str(e)
    # resonant: the combined limit (hyper_parameter_limit) or a typed refusal, never Gamma(0)
    try:
        r = hyper_transform(hypergeometric2F1(rational(1, 3), rational(2, 3), 1, z), "1-z")
        assert r is not None
    except ResonanceNeedsLimit:
        pass


# ---------------------------------------------------------------------------------------------- negative tests

def test_divergent_and_pole_cases_refused():
    with pytest.raises(NoCertifiedMethod):
        hyper_germ(hypergeometricPFQ([1, 2, 3], [rational(1, 2)], z), at=rational(1, 10))
    with pytest.raises(ParameterPole):
        hyper_germ(hypergeometric2F1(1, 2, -3, z), at=rational(1, 2))
    with pytest.raises(UnsupportedDomainError):
        hyper_germ(hypergeometric2F1(rational(1, 3), rational(1, 5), rational(1, 7), z), at=0.5,
                   path=ContinuationPath([rational(1, 2), 1, 2]))


def test_germ_from_path_and_u_function():
    U = hypergeometricU(rational(1, 3), rational(5, 2), z)
    g = hyper_germ(U, at=-4 + I / 10, digits=30)
    assert g.value.agrees(arb_jet(U, -4 + I / 10, 1, 40)[0], 28)
    # U on its cut z < 0: continuous from above (principal), the loop around 0 changes the sheet
    gc = hyper_germ(U, at=-3, digits=30)
    assert gc.value.agrees(arb_jet(U, -3, 1, 40)[0], 28)
    below = hyper_continue(U, ContinuationPath([1, -I, -3]), digits=30)
    assert below != gc and not below.value.overlaps(gc.value)
    r = gc.as_result()
    assert r.trust == "numerically_enclosed" and "Arb" in r.plan.explain()
    assert "Taylor" in below.explain()

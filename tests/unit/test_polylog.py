"""Multiple zeta values, Euler sums, HPLs and Goncharov polylogarithms
(wolfsymb.polylog and the expression heads mzv, hpl, mpl)."""

import itertools
import random
import time

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb import polylog as P

x, y, a = ws.symbols("x y a")


@pytest.fixture(autouse=True)
def _mp_precision():
    # mpmath arithmetic on the returned values needs at least their precision.
    with mp.workdps(300):
        yield


def M(*s, digits=200):
    return P.mzv(*s, digits=digits, output="mpmath")


def close(u, v, digits):
    scale = max(1, abs(v))
    return abs(u - v) <= mp.mpf(10) ** (-digits + 2) * scale


def compositions(w):
    """All compositions of w (tuples of positive integers)."""
    for cuts in itertools.product([0, 1], repeat=w - 1):
        out, cur = [], 1
        for c in cuts:
            if c:
                out.append(cur)
                cur = 1
            else:
                cur += 1
        out.append(cur)
        yield tuple(out)


# --------------------------------------------------------------------- MZVs and Euler sums


def test_known_mzv_values_200_digits():
    with mp.workdps(220):
        pi = mp.pi
        assert close(M(2, 1), mp.zeta(3), 200)
        assert close(M(3, 1), pi**4 / 360, 200)
        assert close(M(2, 2), pi**4 / 120, 200)
        assert close(M(2, 1, 1), mp.zeta(4), 200)
        assert close(M(4, 4), (mp.zeta(4) ** 2 - mp.zeta(8)) / 2, 200)
        for k in range(1, 7):  # zeta({2}^k) = pi^(2k) / (2k + 1)!
            assert close(M(*([2] * k)), pi ** (2 * k) / mp.factorial(2 * k + 1), 200)
        for n in (1, 2):  # zeta({3, 1}^n) = 2 pi^(4n) / (4n + 2)!
            assert close(M(*([3, 1] * n)), 2 * pi ** (4 * n) / mp.factorial(4 * n + 2), 200)


def test_known_euler_sums():
    with mp.workdps(220):
        assert close(M(-1), -mp.log(2), 200)                       # zeta(bar 1)
        assert close(M(-2), -mp.pi**2 / 12, 200)                   # zeta(bar 2)
        assert close(M(-3), -(1 - mp.mpf(2) ** -2) * mp.zeta(3), 200)
        assert close(M(-1, -1), (mp.log(2) ** 2 - mp.zeta(2)) / 2, 200)   # stuffle of zeta(bar 1)^2
        assert close(M(2, -1), mp.zeta(3) - mp.pi**2 * mp.log(2) / 4, 200)
        assert close(M(-2, 1), mp.zeta(3) / 8, 200)
        e = P.euler_sum(2, 1, signs=[1, -1], digits=50, output="mpmath")
        assert close(e, M(2, -1, digits=50), 50)


def test_mzv_duality_up_to_weight_9():
    words = [w for k in range(2, 10) for w in compositions(k) if w[0] >= 2]
    vals = P.mzv_batch(words, digits=100, output="mpmath")
    duals = P.mzv_batch([P.mzv_dual(w) for w in words], digits=100, output="mpmath")
    with mp.workdps(110):
        for w, u, v in zip(words, vals, duals):
            assert close(u, v, 100), w


def test_stuffle_identities_signed_words_250_digits():
    rng = random.Random(7)
    letters = [2, 3, -1, -2, 1, -3]
    for _ in range(25):
        def word():
            w = [rng.choice(letters) for _ in range(rng.randint(1, 3))]
            if w[0] == 1:
                w[0] = 2
            return tuple(w)

        u, v = word(), word()
        prod = P.stuffle(u, v)
        lhs = M(*u, digits=250) * M(*v, digits=250)
        rhs = sum(n * M(*w, digits=250) for w, n in prod.items())
        with mp.workdps(260):
            assert close(lhs, rhs, 250), (u, v)


def test_shuffle_identities_g_words_200_digits():
    # G(u; 1) G(v; 1) = sum over shuffles, with letters 0, 1, -1 (words not
    # starting with 1 and ending in a nonzero letter).
    for su, sv in [((2,), (2,)), ((3, -1), (2,)), ((-2, 1), (-1, -1)), ((2, 1), (-3,)), ((2, -2), (3, 1))]:
        u, v = P.mzv_letters(su), P.mzv_letters(sv)
        words = list(P.shuffle(u, v).items())
        vals = P.G_batch([w for w, _ in words] + [u, v], 1, digits=200, output="mpmath")
        rhs = sum(n * g for (_, n), g in zip(words, vals))
        with mp.workdps(210):
            assert close(vals[-2] * vals[-1], rhs, 200), (su, sv)
        # and the G route agrees with the MZV route: zeta(s) = (-1)^k G(a; 1)
        assert close(vals[-2], (-1) ** len(su) * M(*su), 200)


def test_euler_sums_via_the_path_engine():
    # G(2a; 2) = G(a; 1) runs through the Taylor path engine instead of the
    # fixed-point kernel: an independent check of the Euler sums.
    for s in [(2, -1), (-3, -1, 2), (-1, 2, -2), (3, 1, -1), (-2, -2, 1, 1)]:
        lt = P.mzv_letters(s)
        g = P.G([2 * c for c in lt], 2, digits=60, output="mpmath")
        assert close((-1) ** len(s) * g, M(*s, digits=60), 60), s


def test_batch_matches_single_and_cache():
    words = [w for w in compositions(8) if w[0] >= 2] + [(-2, 3, -1), (-1,), (2, -1, 1)]
    P.clear_cache()
    batch = P.mzv_batch(words, digits=80)
    for w, b in zip(words, batch):
        assert P.mzv(*w, digits=80).real == b.real


def test_mzv_speed():
    P.clear_cache()
    t = time.perf_counter()
    v = P.mzv(3, 5, 3, digits=1000)
    assert time.perf_counter() - t < 2.0
    assert v.real.startswith("0.00263007258764746734524847638164")
    words = [w for w in compositions(12) if w[0] >= 2]
    P.clear_cache()
    t = time.perf_counter()
    P.mzv_batch(words, digits=100)
    assert time.perf_counter() - t < 2.0


def test_mzv_errors():
    with pytest.raises(ws.errors.UnsupportedDomainError):
        P.mzv(1, 2)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        P.mzv(2, 0)


# --------------------------------------------------------------------- HPLs


def H(word, z, digits=40, side=1):
    return P.hpl(word, z, digits=digits, side=side, output="mpmath")


POINTS = [0.3, -0.7, 0.95, mp.mpc(0.3, 0.8), mp.mpc(-2, 1), mp.mpc(0.5, -1.5), mp.mpc(3, 2), -3.5, mp.mpc(1, 0.5)]


@pytest.mark.parametrize("z", POINTS)
def test_hpl_against_polylog(z):
    with mp.workdps(50):
        zz = mp.mpmathify(z)
        for n in range(2, 6):  # H(0^(n-1), 1; x) = Li_n(x)
            assert close(H([0] * (n - 1) + [1], z), mp.polylog(n, zz), 40), (n, z)
        assert close(H([0, -1], z), -mp.polylog(2, -zz), 40)
        assert close(H([1, 0], z), -mp.log(1 - zz) * mp.log(zz) - mp.polylog(2, zz), 40)
        assert close(H([1, 1], z), mp.log(1 - zz) ** 2 / 2, 40)
        assert close(H([-1], z), mp.log(1 + zz), 40)
        assert close(H([0, 0], z), mp.log(zz) ** 2 / 2, 40)


def test_hpl_on_the_cut_uses_x_plus_i0():
    with mp.workdps(50):
        for t in [1.5, 3, 10]:
            # Li2(x + i0) has imaginary part +pi log x; side=-1 gives the conjugate.
            v = H([0, 1], t)
            assert close(v.real, mp.polylog(2, t).real, 40)
            assert close(v.imag, mp.pi * mp.log(t), 40)
            assert close(H([0, 1], t, side=-1), mp.conj(v), 40)
            assert close(H([1], t), -mp.log(t - 1) + 1j * mp.pi, 40)
        assert close(H([-1], -3), mp.log(2) + 1j * mp.pi, 40)
        assert close(H([0], -2), mp.log(2) + 1j * mp.pi, 40)


def test_hpl_argument_transformations():
    with mp.workdps(60):
        z2 = mp.zeta(2)
        for t in [mp.mpf("0.1"), mp.mpf("0.37"), mp.mpf("0.8")]:
            # x -> 1 - x: Li2(x) + Li2(1 - x) = zeta2 - log x log(1 - x)
            lhs = H([0, 1], t, 50) + H([0, 1], 1 - t, 50)
            assert close(lhs, z2 + H([0], t, 50) * H([1], t, 50), 50)
        for t in [mp.mpf(-3), mp.mpf("-0.25")]:
            # x -> 1/x for x < 0: Li2(x) + Li2(1/x) = -zeta2 - log^2(-x)/2
            assert close(H([0, 1], t, 50) + H([0, 1], 1 / t, 50), -z2 - mp.log(-t) ** 2 / 2, 50)
        # conjugation: H(w; conj z, side=-1) = conj H(w; z, side=+1)
        for z in [mp.mpc(2, 0.5), mp.mpc(-1.5, -0.2), mp.mpf(4)]:
            w = [0, 1, -1, 0, 1]
            assert close(H(w, mp.conj(z), 50, side=-1), mp.conj(H(w, z, 50)), 50)


@pytest.mark.parametrize("z", [mp.mpc(0.3, 0.4), mp.mpf(-2.5), mp.mpf(3.7), mp.mpc(-0.9, 0.1), mp.mpf("0.999")])
def test_hpl_shuffle_algebra(z):
    rng = random.Random(11)
    for _ in range(6):
        u = [rng.choice([-1, 0, 1]) for _ in range(rng.randint(1, 3))]
        v = [rng.choice([-1, 0, 1]) for _ in range(rng.randint(1, 3))]
        prod = list(P.shuffle(u, v).items())
        vals = P.hpl_batch([w for w, _ in prod] + [u, v], z, digits=60, output="mpmath")
        rhs = sum(n * h for (_, n), h in zip(prod, vals))
        with mp.workdps(70):
            assert close(vals[-2] * vals[-1], rhs, 58), (u, v, z)


def test_hpl_at_one_gives_mzvs_and_euler_sums():
    with mp.workdps(110):
        assert close(H([0, 1], 1, 100), mp.zeta(2), 100)
        assert close(H([0, 1, 1], 1, 100), mp.zeta(3), 100)
        assert close(H([-1], 1, 100), mp.log(2), 100)
        assert close(H([1, 0], 1, 100), -mp.zeta(2), 100)  # trailing zero, log(1) = 0
        assert close(H([2, 1], 1, 100), mp.zeta(3), 100)   # m-notation
        for w in [(0, -1, 1), (0, 0, 1, -1), (-1, 0, 1, 1), (0, 1, 0, -1, 0)]:
            num = H(list(w), 1, 100)
            exact = ws.evaluate(ws.hpl(1, *w), backend="arb", digits=100)
            assert close(num, mp.mpf(exact.real), 100), w
        # x = -1 through H(a; -1) = (-1)^#nonzero H(-a; 1)
        assert close(H([0, 1], -1, 100), -mp.zeta(2) / 2, 100)
        # arguments extremely close to the singular point 1
        t = 1 - mp.mpf(10) ** -40
        e = mp.mpf(10) ** -40  # Li2(1 - e) = zeta2 - log(1 - e) log(e) - Li2(e)
        assert close(H([0, 1], "1-10^-40", 60), mp.zeta(2) - mp.log(t) * mp.log(e) - mp.polylog(2, e), 60)
        assert close(H([1, 1], "1-10^-40", 60), mp.log(1 - t) ** 2 / 2, 60)


def test_hpl_m_notation_and_errors():
    assert H([2, 1], 0.4) == H([0, 1, 1], 0.4)
    assert H([-3], 0.4) == H([0, 0, -1], 0.4)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        P.hpl([2, 0], 0.5)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        P.hpl([1, 0, 1], 1)  # diverges


def test_hpl_derivative_numerically():
    w = (1, 0, -1, 1)
    d = ws.diff(ws.hpl(x, *w), x)
    assert d == ws.hpl(x, 0, -1, 1) / (1 - x)
    with mp.workdps(60):
        t, h = mp.mpf("0.3"), mp.mpf(10) ** -15
        fd = (H(list(w), t + h, 50) - H(list(w), t - h, 50)) / (2 * h)
        val = ws.evaluate(d, {x: ws.rational(3, 10)}, backend="arb", digits=40)
        assert abs(fd - mp.mpf(val.real)) < mp.mpf(10) ** -25


# --------------------------------------------------------------------- Goncharov G


def G_quad(letters, z):
    """G(a; y) by nested Gauss-Legendre quadrature along the straight path."""
    letters = [mp.mpc(c) for c in letters]
    z = mp.mpc(z)
    if len(letters) == 1:
        return mp.log(1 - z / letters[0])
    return mp.quad(lambda u: z / (z * u - letters[0]) * G_quad(letters[1:], z * u), [0, 1])


def test_g_against_quadrature():
    cases = [
        ([1 + 2j, -0.5 + 1j], 2 - 1j),
        ([3j, 0, 2], 1.5 + 0.5j),
        ([0.5 - 1j, 2, -1 + 0.3j], -1 + 2j),
        ([-2.0, 1 - 1j], 0.7 + 0.2j),
    ]
    with mp.workdps(20):
        for letters, z in cases:
            assert close(P.G(letters, z, digits=18, output="mpmath"), G_quad(letters, z), 16), (letters, z)


def test_g_identities():
    with mp.workdps(60):
        lam = mp.mpc(0.6, -1.3)
        lt = [mp.mpc(1, 1), 0, mp.mpc(-2, 0.5)]
        z = mp.mpc(0.4, 0.9)
        # scaling: G(lam a; lam y) = G(a; y) (no trailing zero, no letter on the path)
        assert close(P.G([lam * c for c in lt], lam * z, 50, output="mpmath"), P.G(lt, z, 50, output="mpmath"), 50)
        # repeated letter: G(a, a; y) = G(a; y)^2 / 2
        g1 = P.G([lt[0]], z, 50, output="mpmath")
        assert close(P.G([lt[0], lt[0]], z, 50, output="mpmath"), g1**2 / 2, 50)
        # singular endpoint: G(0, y; y) = G(0, 1; 1) = -zeta2
        assert close(P.G(["0", "2/3+I/5"], "2/3+I/5", 50, output="mpmath"), -mp.zeta(2), 50)
        # trailing zeros: G(a, 0; y) = log(y) G(a; y) - G(0, a; y)
        u = mp.mpc(-0.5, 2)
        lhs = P.G([u, 0], z, 50, output="mpmath")
        rhs = mp.log(z) * P.G([u], z, 50, output="mpmath") - P.G([0, u], z, 50, output="mpmath")
        assert close(lhs, rhs, 50)


def test_g_letters_from_expressions():
    v = P.G([ws.exp(ws.I * ws.pi / 3), 2], ws.sqrt(2), digits=30, output="mpmath")
    with mp.workdps(40):
        ref = P.G([mp.exp(1j * mp.pi / 3), 2], mp.sqrt(2), digits=30, output="mpmath")
        assert close(v, ref, 28)


# --------------------------------------------------------------------- expressions


def test_l0_rules():
    assert ws.hpl(x) == 1
    assert ws.hpl(x, 0) == ws.log(x)
    assert ws.hpl(x, 1) == -ws.log(1 - x)
    assert ws.hpl(x, -1) == ws.log(1 + x)
    assert ws.hpl(x, 0, 0) == ws.log(x) ** 2 / 2
    assert ws.hpl(x, 2, 1) == ws.hpl(x, 0, 1, 1)  # stored in a-notation
    assert ws.hpl(0, 0, 1) == 0
    assert ws.hpl(3, 1) == -ws.log(2) + ws.I * ws.pi  # x + i0 on the cut
    assert ws.hpl(1, 0, 1) == ws.zeta(2)
    assert ws.hpl(1, 0, 1, 1) == ws.zeta(2, 1)
    assert ws.hpl(1, 1, 0) == -ws.zeta(2)
    assert str(ws.hpl(1, 1)) == "hpl(1, 1)"  # divergent: kept
    assert ws.mpl(y) == 1
    assert ws.mpl(y, 0, 1) == -ws.hpl(y, 0, 1)
    assert ws.mpl(y, 0, 0, 0) == ws.log(y) ** 3 / 6
    assert ws.zeta(2, -1) == ws.parse("zeta(2, -1)")
    zm = ws.parse("zeta(-2, 3)")
    assert str(zm) == "zeta(-2, 3)"


def test_depth_one_alternating_zeta_head():
    # mzv(-s) stays a head (zeta(-s) is the Riemann value); it evaluates as an Euler sum.
    f = ws.function("mzv", -1)
    assert f(3) == ws.zeta(3)
    v = ws.evaluate(f(-1), backend="arb", digits=50)
    assert close(mp.mpf(v.real), -mp.log(2), 50)
    v = ws.evaluate(f(-2), backend="arb", digits=50)
    assert close(mp.mpf(v.real), -mp.pi**2 / 12, 50)


def test_printing_and_reading():
    e = ws.hpl(x, 0, 1, -1) + ws.mpl(y, a, 2) + ws.zeta(3, -1)
    m = ws.to_mathematica(e)
    assert "HPL[{0, 1, -1}, x]" in m and "G[{a, 2}, y]" in m and "MZV[3, -1]" in m
    assert ws.from_mathematica(m) == e
    assert ws.to_text(ws.hpl(x, 0, 1), "fullform") == "HPL[List[0, 1], x]"
    assert ws.parse(ws.to_text(e, "surface")) == e
    assert ws.deserialize(ws.serialize(e)) == e
    assert ws.latex(ws.hpl(x, 0, 1)) == "H_{0, 1}\\left(x\\right)"


def test_mpl_derivatives():
    g = ws.mpl(y, a, 2)
    assert ws.diff(g, y) == ws.mpl(y, 2) / (y - a)
    with mp.workdps(50):
        av, yv, h = mp.mpc(0.5, 1), mp.mpc(1.5, mp.mpf(-2) / 5), mp.mpf(10) ** -15
        fd = (P.G([av + h, 2], yv, 45, output="mpmath") - P.G([av - h, 2], yv, 45, output="mpmath")) / (2 * h)
        d = ws.diff(g, a)
        val = ws.evaluate(d, {a: ws.rational(1, 2) + ws.I, y: ws.rational(3, 2) - ws.rational(2, 5) * ws.I},
                          backend="arb", digits=30)
        assert abs(fd - mp.mpc(val.real, val.imag)) < mp.mpf(10) ** -25


def test_evaluate_expressions():
    v = ws.evaluate(ws.zeta(3, 5, 3) - ws.zeta(2, -1), backend="arb", digits=60)
    ref = P.mzv(3, 5, 3, digits=60, output="mpmath") - P.mzv(2, -1, digits=60, output="mpmath")
    with mp.workdps(70):
        assert close(mp.mpf(v.real), ref, 59)
    v = ws.evaluate(ws.hpl(x, 0, 1, -1), {x: ws.rational(1, 3)}, backend="arb", digits=40)
    assert close(mp.mpf(v.real), H([0, 1, -1], "1/3"), 39)
    v = ws.evaluate(ws.mpl(ws.rational(1, 2), ws.I, 2), backend="arb", digits=30)
    ref = P.G([1j, 2], 0.5, digits=30, output="mpmath")
    assert close(mp.mpc(v.real, v.imag), ref, 29)


# --------------------------------------------------------------------- evaluators and reliability


def test_akhilesh_and_holder_agree_up_to_weight_9():
    words = [w for k in range(2, 10) for w in compositions(k) if w[0] >= 2 and len(w) >= 2]
    a = P.mzv_batch(words, digits=100, output="mpmath", method="akhilesh")
    h = P.mzv_batch(words, digits=100, output="mpmath", method="holder")
    for w, u, v in zip(words, a, h):
        assert close(u, v, 100), w
    with pytest.raises(ws.errors.UnsupportedDomainError):
        P.mzv(2, -1, method="akhilesh")  # Akhilesh's series is for positive indices


def test_evaluator_choice_by_predicted_cost():
    assert P.mzv_method([(3, 5, 3)], digits=100)["method"] == "akhilesh"
    assert P.mzv_method([(3, 5, 3)], digits=3000)["method"] == "holder"
    assert P.mzv_method([(2, -1)], digits=100)["method"] == "holder"
    big = [w for w in compositions(12) if w[0] >= 2]
    assert P.mzv_method(big, digits=100)["method"] == "holder"  # a batch shares suffix sums


@pytest.mark.parametrize("digits", [30, 100, 300, 1000])
def test_verified_digits_against_an_independent_algorithm(digits):
    # The requested digits are verified against the other evaluator at a
    # higher precision, and the certified radius is below 10^-digits |value|.
    for w in [(3, 5, 3), (2, 1, 1, 2), (4, 2)]:
        P.clear_cache()
        b = P.mzv(*w, digits=digits)
        assert b.certified
        with mp.workdps(digits + 40):
            ref = P.mzv(*w, digits=digits + 20, output="mpmath",
                        method="akhilesh" if P.mzv_method([w], digits)["method"] == "holder" else "holder")
            assert abs(mp.mpf(b.real) - ref) <= mp.mpf(10) ** (-digits + 1) * abs(ref), (w, digits)
        if digits <= 250:  # Ball.radius is a double (clamped at 2^-1000)
            assert b.radius <= 10.0 ** (-digits) * abs(float(ref))
    if digits <= 300:
        h = P.hpl([0, 1, 0, -1, 1], "2/7", digits=digits)
        ref = P.hpl([0, 1, 0, -1, 1], "2/7", digits=digits + 30, output="mpmath")
        assert abs(mp.mpf(h.real) - ref) <= mp.mpf(10) ** (-digits + 1) * abs(ref)


def test_survey_golden_identities_300_digits():
    with mp.workdps(320):
        z2, z3, z4, z5 = (M(n, digits=300) for n in (2, 3, 4, 5))
        assert close(z2**2, 2 * M(2, 2, digits=300) + z4, 300)
        assert close(z2 * z3, M(2, 3, digits=300) + M(3, 2, digits=300) + z5, 300)
        assert close(M(3, 1, digits=300), z4 / 4, 300)
        for n in range(1, 8):
            assert close(M(*([2] * n), digits=300), mp.pi ** (2 * n) / mp.factorial(2 * n + 1), 300)


def test_endpoint_behaviour_word_by_word():
    assert close(H([0, 1], 1, 50), mp.zeta(2), 50)          # finite
    with pytest.raises(ws.errors.UnsupportedDomainError):  # divergent: raises, never a number
        P.hpl([1], 1)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        P.hpl([1, 0, 1], 1)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        P.G([2, 3], 2)
    assert str(ws.hpl(1, 1)) == "hpl(1, 1)"
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.evaluate(ws.hpl(1, 1), backend="arb", digits=20)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        P.mzv(1, 2)  # zeta(1, 2) diverges in the decreasing-index convention


def test_gpl_conversion_signs():
    for z in ["1/3", "-2/5", "3/2+I"]:
        assert close(H([1], z, 40), -P.G([1], z, 40, output="mpmath"), 40)
        assert close(H([0, 1, -1], z, 40), -P.G([0, 1, -1], z, 40, output="mpmath"), 40)
        assert close(H([1, 1, 0], z, 40), P.G([1, 1, 0], z, 40, output="mpmath"), 40)
    assert ws.mpl(x, 1) == -ws.hpl(x, 1)


def test_branch_sides_are_not_identified():
    for w in ([1], [0, 1], [1, 0, -1], [-1, 0]):
        for t in (3, -4):
            up, down = H(w, t, 30, side=1), H(w, t, 30, side=-1)
            if close(up, down, 25):
                continue  # this word has no discontinuity at this point
            assert abs(up.imag - down.imag) > 1, (w, t)
    assert abs(H([0, 1], 3, 30).imag - H([0, 1], 3, 30, side=-1).imag) > 6


def test_hpl_at_minus_one_routes_and_agrees():
    # H(a; -1) goes to the MZV kernel; scaling G(2a; -2) = G(a; -1) takes the path engine.
    for w in ([0, 1], [0, -1, 1], [1, 0, 0, -1], [0, -1, -1, 1]):
        sign = (-1) ** sum(1 for c in w if c == 1)
        g = P.G([2 * c for c in w], -2, digits=60, output="mpmath")
        assert close(H(w, -1, 60), sign * g, 60), w


def test_certified_flags():
    assert P.mzv(2, 1).certified and P.hpl([0, 1], 3).certified and P.G([1, 2], "1/2").certified
    assert ws.evaluate(ws.zeta(3, -1) + ws.hpl(ws.rational(1, 2), 0, 1), backend="arb", digits=30).certified
    # eta words of depth >= 2 use an estimated asymptotic tail: not certified
    assert not ws.evaluate(ws.eta(2 * ws.I + 1, 2, 3), backend="arb", digits=20).certified


# ---------------------------------------------------------------- series of hpl heads

def test_hpl_series_at_zero_and_regular_points():
    x = ws.symbol("x")
    assert ws.series(ws.hpl(x, 0, 1), x, 0, 4).truncate() == x + x**2 / 4 + x**3 / 9 + x**4 / 16
    s = ws.series(ws.hpl(x, 1, 0), x, 0, 2).truncate()  # trailing zeros give log x
    assert ws.expand(s) == ws.expand(x * (ws.log(x) - 1) + x**2 * (ws.log(x) / 2 - ws.rational(1, 4)))
    t = ws.series(ws.hpl(x, 0, 1), x, ws.rational(1, 2), 1).truncate()
    assert t == ws.hpl(ws.rational(1, 2), 0, 1) + 2 * ws.log(2) * (x - ws.rational(1, 2))
    for w in [(1, 0, -1), (-1, 0, 0, 1)]:
        s = ws.series(ws.hpl(x, *w), x, 0, 30).truncate()
        xx = ws.rational(1, 5)
        d = ws.evaluate(ws.substitute(s, {x: xx}) - ws.hpl(xx, *w), backend="arb", digits=15)
        assert abs(float(d.real)) < 1e-15
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.series(ws.hpl(x, 0, 1), x, 1, 2)

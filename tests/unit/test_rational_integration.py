"""Integration of rational functions (integration plan P4): Hermite reduction and Lazard-Rioboo-Trager in
C++, the rootSum head, Rioboo's real forms; a randomized corpus checked by differentiation and continuity.

Run as a script for the corpus timings (new path against the previous partial-fraction rules):
    .venv/bin/python tests/unit/test_rational_integration.py
"""

import random
import time

import pytest

import wolfsymb as ws
from wolfsymb import atan, diff, log, oo, pi, sqrt
from wolfsymb.calculus import integrate, is_zero
from wolfsymb.errors import UnsupportedDomainError

x, t, a = ws.symbols("x t a")


def _count(F, name):
    return str(F).count(name + "(")


def _residual(F, f, at):
    v = ws.substitute(diff(F, x) - f, {x: at})
    return abs(complex(ws.evaluate(v, backend="arb", digits=20)))


# ---------------------------------------------------------------- the gate examples

@pytest.mark.parametrize("f", [1 / (x**3 + x + 1), 1 / (x**4 + 1), 1 / (x**5 + 1), (x**2 + 1) / (x**4 - x**2 + 1)])
def test_gate_examples_are_integrated_and_verified(f):
    F = integrate(f, x)
    assert is_zero(diff(F, x) - f)
    for at in (ws.rational(1, 3), ws.rational(-7, 4), 3):
        assert _residual(F, f, at) < 1e-15


def test_quartic_x4_plus_1_two_logs_two_atans():
    F = integrate(1 / (x**4 + 1), x)
    assert _count(F, "log") == 2 and _count(F, "atan") == 2
    expected = (sqrt(2) / 8 * (log(x**2 + sqrt(2) * x + 1) - log(x**2 - sqrt(2) * x + 1))
                + sqrt(2) / 4 * (atan(sqrt(2) * x + 1) + atan(sqrt(2) * x - 1)))
    assert is_zero(F - expected)
    assert "I" not in str(F)


def test_rioboo_polynomial_arctangents():
    # atan of x/(1 - x^2) would jump at x = +-1; Rioboo's algorithm gives polynomial arguments
    assert integrate((x**2 + 1) / (x**4 - x**2 + 1), x) == atan(x) + atan(x**3)
    F = integrate((x**4 - 3 * x**2 + 6) / (x**6 - 5 * x**4 + 5 * x**2 + 4), x)
    assert _count(F, "atan") == 3 and "log" not in str(F)


def test_x5_plus_1_in_radicals():
    F = integrate(1 / (x**5 + 1), x)
    # the shortest verified form wins: cos/sin of multiples of pi/10 here, radicals sqrt(10 - 2 sqrt(5)) with
    # rational_forms="radicals" elsewhere in the tower
    assert "rootSum" not in str(F) and ("sqrt(10 - 2 * sqrt(5))" in str(F) or "cos(pi / 5)" in str(F))
    assert _count(F, "log") == 3 and _count(F, "atan") == 2


def test_cubic_stays_rootsum_and_pure_cubic_is_explicit():
    F = integrate(1 / (x**3 + x + 1), x)
    assert F == ws.root_sum(t**3 + t + 1, log(x - t) / (3 * t**2 + 1), t)       # Mathematica's RootSum form
    assert ws.free_symbols(F) == {x}
    G = integrate(1 / (x**3 + 2), x)
    assert "rootSum" not in str(G) and "2^(1/3)" in str(G)


@pytest.mark.parametrize("f", [1 / (x**4 + x**2 + 1), 1 / (x**4 - 2), 1 / (x**6 + 1), 1 / (x**4 + 2 * x**2 + 3),
                               x**7 / (x**2 + 1)**3 + 1 / (x - 1)**2, (3 * x**5 - 2) / (x**2 - 2)**2,
                               1 / (x**8 + 1), 1 / ((x**2 + 1) * (x**2 + 4)**2)])
def test_explicit_forms(f):
    F = integrate(f, x)
    assert "I" not in str(F)
    assert _residual(F, f, ws.rational(5, 7)) < 1e-15


def test_definite_rational_integrals():
    assert integrate(1 / (x**4 + 1), x, -oo, oo) == pi / sqrt(2)
    assert integrate(1 / (1 + x**2), x, -oo, oo) == pi
    assert is_zero(integrate((x**2 + 1) / (x**4 - x**2 + 1), x, -oo, oo) - 2 * pi)
    v = integrate((x**2 + 1) / (x**4 - x**2 + 1), x, 0, 2)       # across x = 1 (no jump)
    assert v == atan(2) + atan(8)
    num = ws.integrate((x**2 + 1) / (x**4 - x**2 + 1), x, 0, 2, backend="arb", digits=20)
    assert abs(complex(ws.evaluate(v, backend="arb", digits=20)) - complex(num)) < 1e-15
    v = integrate(1 / (x**2 + 1)**2, x, 0, 1)
    assert abs(complex(ws.evaluate(v - (pi / 8 + ws.rational(1, 4)), backend="arb", digits=20))) < 1e-18


def test_parameters_use_the_partial_fraction_rules():
    F = integrate(1 / (x**2 + a**2), x)
    assert is_zero(diff(F, x) - 1 / (x**2 + a**2))
    with pytest.raises(UnsupportedDomainError):
        integrate(1 / (x**3 + a), x)


# ---------------------------------------------------------------- rootSum

def test_root_sum_values_and_derivative():
    assert ws.root_sum(t**3 - 2 * t + 5, t**2, t) == 4
    assert ws.root_sum(t**3 - 2 * t + 5, 7, t) == 21
    assert ws.root_sum(2 * t - 6, log(x - t), t) == log(x - 3)
    v = ws.root_sum(t**2 + 1, 1 / (x - t), t)
    assert is_zero(v - 2 * x / (x**2 + 1))
    R = ws.root_sum(t**3 + t + 1, log(x - t) / (3 * t**2 + 1), t)
    assert ws.free_symbols(R) == {x}
    assert ws.substitute(R, {t: 5}) == R                      # t is bound
    assert is_zero(diff(R, x) - 1 / (x**3 + x + 1))
    assert ws.to_mathematica(R).startswith("RootSum[Function[t, ")


def test_root_sum_numerics_match_quadrature():
    F = integrate(1 / (x**3 + x + 1), x)
    num = ws.integrate(1 / (x**3 + x + 1), x, 0, 1, backend="arb", digits=25)
    val = ws.evaluate(ws.substitute(F, {x: 1}) - ws.substitute(F, {x: 0}), backend="arb", digits=25)
    assert abs(complex(val) - complex(num)) < 1e-20


def test_root_sum_explicit():
    R = ws.root_sum(t**2 - 2, t * log(x - 2 * t), t)
    E = ws.root_sum_explicit(R)
    assert "rootSum" not in str(E)
    assert is_zero(diff(E, x) - diff(R, x))
    # Mathematica's form of the 1/(x^3 + 2) log part, converted to the real form
    R2 = ws.root_sum(t**3 + 2, log(x - t) / (3 * t**2), t)
    E2 = ws.root_sum_explicit(R2)
    assert "rootSum" not in str(E2) and is_zero(diff(E2, x) - 1 / (x**3 + 2))
    assert ws.root_sum_explicit(ws.root_sum(t**3 + t + 1, log(x - t), t)).kind == "call"


def test_root_sum_in_scripts():
    import io
    from wolfsymb.script import run_text
    out = io.StringIO()
    run_text("rootSum(t^2 - 3 t + 2, t^3, t)\nintegrate(1/(x^3 + x + 1), x)", out=out)
    text = out.getvalue()
    assert "9" in text and "rootSum(" in text


# ---------------------------------------------------------------- randomized corpus

def _is_irreducible(p):
    f = ws.factor(p)
    parts = f.args if f.kind == "mul" else [f]
    nonconst = [g for g in parts if x in ws.free_symbols(g)]
    return len(nonconst) == 1 and nonconst[0].kind != "pow"


def _irreducible(rng, deg):
    while True:
        cs = [rng.randint(-4, 4) for _ in range(deg)] + [rng.choice([1, 1, 2, 3])]
        if cs[0] == 0 and deg > 1:
            continue
        p = sum((c * x**k for k, c in enumerate(cs)), ws.number(0))
        if _is_irreducible(p):
            return p


def corpus(n=320, seed=20261025, max_deg=8, degrees=(1, 1, 2, 2, 3, 4)):
    """Deterministic rational functions: denominators with repeated and irreducible factors (total degree
    <= max_deg, irreducible factors of the given degrees), numerators of degree up to deg D + 1."""
    rng = random.Random(seed)
    out = []
    while len(out) < n:
        D, deg = ws.number(1), 0
        for _ in range(rng.randint(1, 3)):
            d = rng.choice(degrees)
            m = rng.choice([1, 1, 1, 2, 2, 3])
            if deg + d * m > max_deg:
                continue
            D = D * _irreducible(rng, d) ** m
            deg += d * m
        if deg == 0:
            continue
        nd = rng.randint(0, deg + 1)
        N = sum((rng.randint(-5, 5) * x**k for k in range(nd + 1)), ws.number(0))
        if N == 0:
            continue
        out.append(ws.together(N / D))
    return out


def _real_poles(f):
    import numpy as np
    den = ws.factor(ws.denominator(ws.together(f)))
    out = []
    for g in (den.args if den.kind == "mul" else [den]):
        if g.kind == "pow":
            g = g.args[0]
        if x not in ws.free_symbols(g):
            continue
        cs = ws.coefficients(ws.expand(g), x)
        roots = np.roots([float(complex(ws.evaluate(cs.get(k, 0), backend="arb", digits=17)).real)
                          for k in range(max(cs), -1, -1)])
        out += [r.real for r in roots if abs(r.imag) < 1e-9]
    return sorted(out)


def _continuous(F, f, poles):
    """F(b) - F(a) equals the numerical integral on segments between real poles (no jumps)."""
    edges = [-6.0] + [p for p in poles if -6 < p < 6] + [6.0]
    for lo, hi in zip(edges, edges[1:]):
        if hi - lo < 0.6:
            continue
        ia, ib = int((lo + 0.25) * 1000) + 1, int((hi - 0.25) * 1000) - 1
        if ib <= ia:
            continue
        a0, b0 = ws.rational(ia, 1000), ws.rational(ib, 1000)
        num = complex(ws.integrate(f, x, a0, b0, backend="arb", digits=15))
        val = complex(ws.evaluate(ws.substitute(F, {x: b0}) - ws.substitute(F, {x: a0}), backend="arb", digits=15))
        if abs(val - num) > 1e-8 * max(1.0, abs(num)):
            return False
    return True


CORPUS = corpus()
# irreducible factors up to degree 8, denominators up to degree 16
CORPUS_LARGE = corpus(60, seed=8, max_deg=16, degrees=(1, 2, 3, 4, 5, 6, 8))


def test_corpus_size():
    assert len(CORPUS) >= 300


@pytest.mark.parametrize("k", range(0, len(CORPUS), 1))
def test_corpus_integrates_and_verifies(k):
    f = CORPUS[k]
    F = integrate(f, x)                    # differentiated and verified inside integrate
    assert "I" not in str(F)


@pytest.mark.parametrize("k", range(len(CORPUS_LARGE)))
def test_large_corpus_integrates_and_verifies(k):
    f = CORPUS_LARGE[k]
    F = integrate(f, x)
    assert "I" not in str(F)
    assert _residual(F, f, ws.rational(3, 11)) < 1e-12 * max(1.0, abs(complex(ws.evaluate(ws.substitute(f, {x: ws.rational(3, 11)}), backend="arb", digits=20))))


@pytest.mark.parametrize("k", range(0, len(CORPUS), 4))
def test_corpus_continuous_on_the_real_line(k):
    f = CORPUS[k]
    F = integrate(f, x)
    if "rootSum" in str(F) and "log(x - t)" not in str(F):
        pytest.skip("rootSum(R, t log S(t, x), t) values are sums of complex logarithms")
    # rootSum over the poles, sum of c(r) log(x - r): conjugate pairs give real, continuous values
    assert _continuous(F, f, _real_poles(f))


def _bench():  # pragma: no cover - run by hand
    for name, cs in (("corpus", CORPUS), ("large corpus", CORPUS_LARGE)):
        print(f"--- {name}")
        _bench_one(cs)


def _bench_one(CORPUS):  # pragma: no cover
    from wolfsymb import calculus
    stats = {"new": [], "old": [], "rootsum": 0, "old_fail": 0, "old_times_when_ok": [], "new_times_when_old_ok": []}
    for f in CORPUS:
        t0 = time.perf_counter()
        F = integrate(f, x)
        dt = time.perf_counter() - t0
        stats["new"].append(dt)
        stats["rootsum"] += "rootSum" in str(F)
    saved = calculus._int_rational_lrt
    calculus._int_rational_lrt = lambda e, v: None
    try:
        for f, dt_new in zip(CORPUS, stats["new"]):
            t0 = time.perf_counter()
            try:
                integrate(f, x)
                ok = True
            except Exception:  # noqa: BLE001
                ok = False
            dt = time.perf_counter() - t0
            stats["old"].append(dt)
            if ok:
                stats["old_times_when_ok"].append(dt)
                stats["new_times_when_old_ok"].append(dt_new)
            else:
                stats["old_fail"] += 1
    finally:
        calculus._int_rational_lrt = saved
    import statistics as st
    n = len(CORPUS)
    print(f"corpus: {n} rational functions, all integrated and verified by the new path; "
          f"{stats['rootsum']} with rootSum terms")
    print(f"new path: median {st.median(stats['new'])*1e3:.1f} ms, mean {st.mean(stats['new'])*1e3:.1f} ms, "
          f"max {max(stats['new'])*1e3:.1f} ms, total {sum(stats['new']):.2f} s")
    print(f"old path: {n - stats['old_fail']} solved, {stats['old_fail']} failed")
    if stats["old_times_when_ok"]:
        print(f"on the {len(stats['old_times_when_ok'])} cases both solve: old median "
              f"{st.median(stats['old_times_when_ok'])*1e3:.1f} ms, new median "
              f"{st.median(stats['new_times_when_old_ok'])*1e3:.1f} ms")


if __name__ == "__main__":  # pragma: no cover
    _bench()


# ---------------------------------------------------------------- number-field splitting (rational_forms)

TOWER_EXAMPLES = [1 / (x**6 + x**3 + 1), 1 / (x**8 + x**4 + 1), (x**2 + 2) / (x**4 + 4 * x**2 + 2),
                  1 / ((x**2 + x + 1) * (x**4 + x**2 + 3))]


@pytest.mark.parametrize("f", TOWER_EXAMPLES)
def test_number_field_examples_forms(f):
    leaves = ws._core.leaf_count
    Fa = integrate(f, x)
    Fr = integrate(f, x, rational_forms="rootsum")
    Fx = integrate(f, x, rational_forms="radicals")
    assert "rootSum" not in str(Fa) and "I" not in str(Fa)
    assert is_zero(diff(Fa, x) - f) or _residual(Fa, f, ws.rational(2, 5)) < 1e-15
    assert leaves(Fa) <= max(600, 3 * leaves(Fr))
    assert leaves(Fx) <= leaves(Fa) or leaves(Fx) <= 20000
    assert _continuous(Fa, f, _real_poles(f))


def test_rational_forms_option():
    f = 1 / (x**3 + x + 1)
    assert "rootSum" in str(integrate(f, x))
    assert "rootSum" not in str(integrate(f, x, rational_forms="radicals"))
    assert "rootSum" in str(integrate(1 / (x**4 + 4 * x**2 + 2), x, rational_forms="rootsum"))
    with pytest.raises(UnsupportedDomainError):
        integrate(f, x, rational_forms="nope")


def tower_corpus(n=108, seed=20261026):
    """Deterministic rational functions whose log part splits over a quadratic tower: denominators of
    x^4 + b x^2 + c (biquadratics, Q(sqrt) or Q(sqrt, sqrt) towers), x^8 + b x^4 + c and products with a
    quadratic, with small integer numerators."""
    rng = random.Random(seed)
    out = []
    while len(out) < n:
        b, c = rng.randint(-6, 6), rng.randint(1, 9)
        base = rng.choice([x**4 + b * x**2 + c, x**8 + b * x**4 + c, (x**2 + rng.randint(1, 4) * x + rng.randint(2, 5))
                           * (x**4 + b * x**2 + c)])
        if not _is_irreducible(base) and base.kind != "mul":
            continue
        N = sum((rng.randint(-4, 4) * x**k for k in range(rng.randint(0, 3))), ws.number(0)) + rng.randint(1, 3)
        out.append(ws.together(N / base))
    return out


TOWER = tower_corpus()


def test_tower_corpus_real_continuous_and_sized():
    assert len(TOWER) >= 100
    leaves = ws._core.leaf_count
    explicit = shorter = 0
    t0 = time.time()
    for f in TOWER:
        Fa = integrate(f, x)                    # verified by differentiation inside integrate
        assert "I" not in str(Fa)
        Fr = integrate(f, x, rational_forms="rootsum")
        if "rootSum" not in str(Fa):
            explicit += 1
            assert leaves(Fa) <= max(600, 3 * leaves(Fr))
            shorter += leaves(Fa) <= leaves(Fr)
        assert _continuous(Fa, f, _real_poles(f))
    print(f"tower corpus: {len(TOWER)} integrands, {explicit} explicit, {shorter} not longer than rootSum, "
          f"{time.time() - t0:.1f} s")
    assert explicit >= len(TOWER) // 2

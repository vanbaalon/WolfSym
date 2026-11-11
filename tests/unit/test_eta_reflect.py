"""eta_reflect: eta(u, w) through eta words at -u, the monotangents per_k(u) and MZVs.

Numerical checks use the C++ Arb eta evaluator (wolfsymb.eta.eval_words) for both sides, per_k(u) from
Pi Coth[Pi u] and Arb values of the reduced MZV coefficients; the tolerance is 1e-30 at 45 digits."""

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb.eta import eval_words
from wolfsymb.eta_reflect import eta_reflect, eta_reflect_raw, per_poly
from wolfsymb.mathematica_bridge import Session

DIGITS = 45
TOL = mp.mpf("1e-30")
POINTS = [("3/10", "7/10"), ("17/10", "-2/5"), ("-21/10", "1/5")]   # u = 0.3+0.7i, 1.7-0.4i, -2.1+0.2i


def _q(s):
    n, _, d = s.partition("/")
    return mp.mpf(n) / mp.mpf(d or 1)


def _pt(re, im, sign=1, shift=0):
    return ws.from_mathematica(f"{sign}*(({re}) + ({im})*I) + {shift}*I")


def _c(t):
    return mp.mpc(mp.mpf(t[0]), mp.mpf(t[1]))


def per_num(k, u):
    x = mp.coth(mp.pi * u)
    return mp.pi ** k * sum(mp.mpf(c.numerator) / c.denominator * x ** i for i, c in enumerate(per_poly(k)))


_COEF: dict = {}


def coef_num(c):
    key = ws.to_mathematica(c)
    if key not in _COEF:
        b = ws.evaluate(c, backend="arb", digits=DIGITS)
        _COEF[key] = mp.mpc(mp.mpf(str(b.real)), mp.mpf(str(b.imag)))
    return _COEF[key]


def residual(word, form):
    r = eta_reflect(word, form=form)
    shift = 0 if form == "minus_u" else 1
    ws_ = sorted({w for _, _, w, _ in r.terms if w})
    rhs_vals = eval_words([list(w) for w in ws_], [_pt(a, b, -1, shift) for a, b in POINTS], digits=DIGITS) if ws_ else []
    lhs_vals = eval_words([list(word)], [_pt(a, b) for a, b in POINTS], digits=DIGITS)[0]
    worst = mp.mpf(0)
    for i, (a, b) in enumerate(POINTS):
        u = mp.mpc(_q(a), _q(b))
        tot = mp.mpc(0)
        for c, k, w, p in r.terms:
            e = _c(rhs_vals[ws_.index(w)][i]) if w else 1
            tot += coef_num(c) * (per_num(k, u) if k else 1) * u ** (-p) * e
        lhs = _c(lhs_vals[i])
        worst = max(worst, abs(tot - lhs) / max(1, abs(lhs)))
    return worst


def compositions(n):
    if n == 0:
        yield ()
        return
    for a in range(1, n + 1):
        for rest in compositions(n - a):
            yield (a,) + rest


WORDS_8_4 = [w for n in range(1, 9) for w in compositions(n) if len(w) <= 4]


def test_word_count():
    assert len(WORDS_8_4) == 162
    assert sum(1 for w in WORDS_8_4 if w[0] == 1 or w[-1] == 1) > 80


def test_per_poly_matches_coth_derivatives():
    mp.mp.dps = 40
    u = mp.mpc("0.3", "0.7")
    f = lambda z: mp.pi * mp.coth(mp.pi * z)
    for k in range(1, 7):
        ref = (-1) ** (k - 1) / mp.factorial(k - 1) * mp.diff(f, u, k - 1)
        assert abs(per_num(k, u) - ref) < mp.mpf("1e-25")
        direct = mp.nsum(lambda n: (u + 1j * n) ** (-k), [-mp.inf, mp.inf]) if k >= 2 else None
        if direct is not None:
            assert abs(per_num(k, u) - direct) < mp.mpf("1e-20")


@pytest.mark.parametrize("k", range(1, 13))
def test_depth_one_identity_exact(k):
    """eta(u, k) + (-1)^k eta(-u, k) = per_k(u) + u^-k, exactly (both forms)."""
    t = {(kk, w, a): str(c) for c, kk, w, a in eta_reflect((k,)).terms}
    assert t == {(k, (), 0): "1", (0, (k,), 0): str(-(-1) ** k), (0, (), k): "1"}
    t = {(kk, w, a): str(c) for c, kk, w, a in eta_reflect((k,), form="minus_u_plus_i").terms}
    assert t == {(k, (), 0): "1", (0, (k,), 0): str(-(-1) ** k)}


def test_depth_one_expression():
    u = ws.symbol("u")
    e = eta_reflect((3,), u=u).to_expr()
    assert ws.to_mathematica(e) == "eta[-u, 3] + etaPeriodic[3, u] + 1/u^3"


@pytest.mark.parametrize("form", ["minus_u", "minus_u_plus_i"])
def test_numeric_weight8_depth4(form):
    mp.mp.dps = 60
    bad = [(w, residual(w, form)) for w in WORDS_8_4]
    bad = [(w, mp.nstr(r, 3)) for w, r in bad if r > TOL]
    assert not bad


@pytest.mark.parametrize("word", [(1, 1, 1, 1, 1, 1), (2, 1, 1, 1, 2), (1, 3, 1, 2, 2),
                                  (3, 2, 2, 1, 2), (2, 1, 2, 1, 2, 1), (5, 4), (1, 1, 4, 1, 3)])
def test_numeric_sample_beyond(word):
    mp.mp.dps = 60
    assert residual(word, "minus_u") < TOL


def test_linear_in_periodic_and_homogeneous_weight():
    for w in [(2, 1, 3), (1, 1, 2, 1), (4, 1, 2)]:
        for (k, ew, a), coef in eta_reflect_raw(w):
            for zw in coef:
                assert sum(zw) + k + sum(ew) + a == sum(w)


def test_konishi_depth_two_rule():
    """The corrected depth-2 rule in the Konishi convention, KonishiEtaBar[{2,1},u] = -eta(-u, 1, 2)
    = eta(u,1,2) - eta(u,2) per_1 + eta(u,3) + I EulerGamma per_2 - eta(u,1)/u^2 + per_1/u^2."""
    mp.mp.dps = 60
    for a, b in POINTS:
        u = mp.mpc(_q(a), _q(b))
        v = eval_words([[1, 2], [2], [3], [1]], [_pt(a, b)], digits=DIGITS)
        e12, e2, e3, e1 = (_c(x[0]) for x in v)
        bar = -_c(eval_words([[1, 2]], [_pt(a, b, -1)], digits=DIGITS)[0][0])
        rhs = e12 - e2 * per_num(1, u) + e3 + 1j * mp.euler * per_num(2, u) - e1 / u ** 2 + per_num(1, u) / u ** 2
        assert abs(bar - rhs) < TOL


def test_bridge_op():
    s = Session()
    r = s.handle({"op": "eta_reflect", "word": [3], "var": "v", "id": 7})
    assert r["ok"] and r["output"] == "eta[-v, 3] + etaPeriodic[3, v] + 1/v^3"
    r = s.handle({"op": "eta_reflect", "word": [1, 2], "form": "minus_u_plus_i"})
    assert r["ok"] and "eta[I - u, 1, 2]" in r["output"] and "EulerGamma" in r["output"]
    r = s.handle({"op": "eta_reflect", "word": [2] * 11})
    assert not r["ok"] and r["error"]["code"] == "E_ETA_WEIGHT"
    r = s.handle({"op": "eta_reflect", "word": [1, 2], "form": "nope"})
    assert not r["ok"] and r["error"]["code"] == "E_ETA"

"""Special-values registry (wolfsymb.specialvalues, plan C4).

Every sample of every registered rule is checked at 50 digits twice: (1) Arb (`evaluate(..., backend="arb")`)
on the unevaluated head against Arb on the closed form, and (2) mpmath (independent of the kernel; skipped when
mpmath is not installed) on the head against Arb on the closed form.
"""

import pytest

import wolfsymb as ws
from wolfsymb import api, specialvalues as sv
from wolfsymb.api import I, evaluate, gamma, number, pi, rational, sqrt

try:
    import mpmath as mp
except ImportError:                                  # pragma: no cover
    mp = None

DIGITS = 50
TOL = 1e-45
x = api.symbol("x")


def _expr(rule, sample):
    sample = tuple(api._as_expr(s) for s in sample)
    if rule.head == "mul":
        out = number(1)
        for f in sample:
            out = out * f
        return out
    fn = {"Gamma": gamma, "polyLog": api.polyLog}.get(rule.head) or getattr(api, rule.head, None)
    if fn is None:
        try:
            fn = api._core.builtin_function(rule.head, sample[0].context, len(sample))
        except ValueError:                           # a function the kernel only parses (dirichletEta)
            fn = api.function(rule.head, len(sample))
    return fn(*sample)


def _ball(e):
    if e.kind == "call" and e.head.name == "dirichletEta":          # Arb has no eta: use eta(s) = (1 - 2^(1-s)) zeta(s)
        e = (1 - 2 ** (1 - e.args[0])) * api.zeta(e.args[0])
    b = evaluate(e, backend="arb", digits=DIGITS + 10)
    assert b.certified
    return b


def _num(b):
    if mp is None:
        return complex(float(b.real), float(b.imag))
    return mp.mpc(mp.mpf(b.real), mp.mpf(b.imag))


_MP = {"zeta": lambda s: mp.zeta(s), "hurwitzZeta": lambda s, a: mp.zeta(s,a),
       "polyLog": lambda s, z: mp.polylog(s, z),
       "besselJ": lambda n, z: mp.besselj(n, z), "besselY": lambda n, z: mp.bessely(n, z),
       "besselI": lambda n, z: mp.besseli(n, z), "besselK": lambda n, z: mp.besselk(n, z),
       "Gamma": lambda z: mp.gamma(z), "ellipticK": lambda m: mp.ellipk(m),
       "ellipticE": lambda *a: mp.ellipe(*a) if len(a) == 1 else mp.ellipe(a[0], a[1]),
       "ellipticF": lambda p, m: mp.ellipf(p, m),
       "airyAi": lambda z: mp.airyai(z), "airyBi": lambda z: mp.airybi(z),
       "airyAiPrime": lambda z: mp.airyai(z, derivative=1), "airyBiPrime": lambda z: mp.airybi(z, derivative=1),
       "polygamma": lambda m, z: mp.polygamma(m, z), "dirichletEta": lambda s: mp.altzeta(s),
       "sin": mp.sin, "cos": mp.cos, "tan": mp.tan, "sec": mp.sec, "csc": mp.csc, "cot": mp.cot}


def _mpval(e):
    """The expression through mpmath (numbers, pi, I, sums, products, powers, the heads in _MP)."""
    k = e.kind
    if k == "number":
        if e == I:
            return mp.mpc(0, 1)
        try:
            v = e.to_python()
        except TypeError:                            # Gaussian rational a + b I
            b = _ball(e)
            return mp.mpc(mp.mpf(b.real), mp.mpf(b.imag))
        return mp.mpf(v.numerator) / v.denominator if hasattr(v, "numerator") else mp.mpf(v)
    if k == "constant":
        assert str(e) in ("pi", "eulerGamma")
        return mp.pi if str(e) == "pi" else mp.euler
    if k == "add":
        return sum((_mpval(a) for a in e.args), mp.mpf(0))
    if k == "mul":
        out = mp.mpf(1)
        for a in e.args:
            out *= _mpval(a)
        return out
    if k == "pow":
        return _mpval(e.args[0]) ** _mpval(e.args[1])
    if k == "call":
        return _MP[e.head.name](*[_mpval(a) for a in e.args])
    raise AssertionError(f"mpmath evaluator: {e}")


CASES = [pytest.param(r, s, id=f"{r.name}|{i}|{j}") for i, r in enumerate(sv.rules()) for j, s in enumerate(r.samples)]


def _close(a, b):
    scale = max(1, abs(complex(b)) if mp is None else float(abs(b)))
    return abs(a - b) <= TOL * scale


@pytest.mark.parametrize("rule,sample", CASES)
def test_entry_against_arb_and_mpmath(rule, sample):
    mp_prec = mp.mp.dps if mp else None
    if mp:
        mp.mp.dps = 70
    try:
        head = _expr(rule, sample)
        value = sv.special_value(head)
        assert value is not None, f"{rule.name}: no value at {head}"
        v = _num(_ball(value))
        h = _num(_ball(head))
        assert _close(h, v), f"{rule.name} {head}: Arb head {h} vs closed form {v} ({rule.source})"
        if mp:
            m = _mpval(head)
            assert _close(m, v), f"{rule.name} {head}: mpmath head {m} vs closed form {v}"
    finally:
        if mp:
            mp.mp.dps = mp_prec


def test_registry_api():
    assert {"zeta", "polyLog", "besselJ", "besselY", "besselI", "besselK", "Gamma", "ellipticK", "ellipticE",
            "sin", "cos", "tan", "sec", "csc", "cot", "mul"} <= set(sv.heads())
    assert all(r.source for r in sv.rules()), "every entry records its reference"
    with pytest.raises(ValueError):
        sv.register("zeta", lambda a: False, lambda a: None, samples=())


def test_registration_by_another_stage():
    rule = sv.register("zeta", lambda a: a[0] == rational(1, 2) and False, lambda a: number(0), "never",
                       "test", samples=[rational(1, 2)])
    try:
        assert sv.special_value(api.zeta(rational(1, 2))) is None
        rule.matcher = lambda a: a[0] == rational(1, 2)
        rule.value_fn = lambda a: number(7)
        assert sv.special_value(api.zeta(rational(1, 2))) == number(7)
    finally:
        sv.unregister(rule)
    assert sv.special_value(api.zeta(rational(1, 2))) is None


def test_special_values_walks_and_cascades():
    e = 3 * api.zeta(4) + api.polyLog(2, 1) * x + api.sin(pi / 5) ** 2 + api.besselJ(rational(1, 2), x)
    r = sv.special_values(e, report=True)
    out = r["value"]
    assert "zeta" not in str(out) and "polyLog" not in str(out) and "besselJ" not in str(out)
    assert {s for _, _, s in r["applied"]} and len(r["applied"]) >= 4
    # nothing known: untouched
    for u in (api.zeta(3), api.zeta(x), api.polyLog(2, x), api.besselJ(rational(1, 3), x), api.sin(pi / 7),
              api.sin(pi / 7 + x), api.besselJ(rational(1, 2), 0)):
        assert sv.special_values(u) == u


def test_known_closed_forms():
    assert sv.special_value(api.zeta(2)) == pi ** 2 / 6
    assert sv.special_value(api.zeta(-1)) == rational(-1, 12)
    assert sv.special_value(api.zeta(-4)) == number(0)
    assert sv.special_value(api.zeta(0)) == rational(-1, 2)
    assert sv.special_values(api.polyLog(3, -1)) == rational(-3, 4) * api.zeta(3)
    assert sv.special_value(gamma(rational(5, 2))) == rational(3, 4) * sqrt(pi)
    assert sv.special_values(gamma(rational(1, 3)) * gamma(rational(2, 3))) == 2 * pi / sqrt(3)
    assert sv.special_value(api.besselJ(rational(1, 2), x)) is not None


def test_trig_untabulated_denominators_stay():
    for q in (rational(1, 7), rational(1, 9), rational(1, 11), rational(2, 13), rational(1, 40), rational(1, 120)):
        assert sv.special_value(api.sin(pi * q)) is None


def test_simplify_hook():
    assert api.simplify(api.zeta(2) + 1) == pi ** 2 / 6 + 1

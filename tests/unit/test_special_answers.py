"""The special-function heads added for integration answers (plan P7): sinIntegral, cosIntegral, sinhIntegral,
coshIntegral, logIntegral, erfi, fresnelS, fresnelC, polyLog. Values against reference digits (Mathematica's
conventions), derivatives, L0 values, names, LaTeX and the catalogue claims."""

import pytest

import wolfsymb as w
from wolfsymb.catalogue import function_catalogue

x = w.symbol("x")
r = w.rational

# value at 3/2 (and the reference digits, Mathematica N[..., 20])
VALUES = [
    (w.sinIntegral, "1.3246835311721196805"),
    (w.cosIntegral, "0.47035631719539988668"),
    (w.sinhIntegral, "1.7006525157682152449"),
    (w.coshIntegral, "1.6006329333615825930"),
    (w.logIntegral, "0.12506498631529635599"),
    (w.erfi, "4.5847332572844269422"),
    (w.fresnelS, "0.69750496008209301308"),
    (w.fresnelC, "0.44526117603982153506"),
]


@pytest.mark.parametrize("fn,ref", VALUES)
def test_values(fn, ref):
    v = w.evaluate(fn(r(3, 2)), backend="arb", digits=20)
    assert abs(float(v) - float(ref)) < 1e-15


def test_polylog_values_and_rules():
    assert abs(float(w.evaluate(w.polyLog(2, r(1, 2)), backend="arb", digits=20)) - 0.58224052646501250590) < 1e-15
    assert w.polyLog(2, 0) == 0 and w.polyLog(1, x) == -w.log(1 - x) and w.polyLog(0, x) == x / (1 - x)
    assert w.polyLog(3, 1) == w.zeta(3)
    assert w.diff(w.polyLog(2, x), x) == -w.log(1 - x) / x
    assert w.diff(w.polyLog(3, x), x) == w.polyLog(2, x) / x
    v = complex(w.evaluate(w.polyLog(2, 3), backend="arb", digits=20))       # on the cut: Mathematica's value
    assert abs(v - complex(2.3201804233130983964, -3.4513922952232026614)) < 1e-12


def test_derivatives_and_zero_values():
    assert w.diff(w.sinIntegral(x), x) == w.sin(x) / x
    assert w.diff(w.cosIntegral(x), x) == w.cos(x) / x
    assert w.diff(w.sinhIntegral(x), x) == w.sinh(x) / x
    assert w.diff(w.coshIntegral(x), x) == w.cosh(x) / x
    assert w.diff(w.logIntegral(x), x) == 1 / w.log(x)
    assert w.diff(w.erfi(x), x) == 2 * w.exp(x ** 2) / w.sqrt(w.pi)
    assert w.diff(w.fresnelS(x), x) == w.sin(w.pi * x ** 2 / 2)
    assert w.diff(w.fresnelC(x), x) == w.cos(w.pi * x ** 2 / 2)
    for fn in (w.sinIntegral, w.sinhIntegral, w.erfi, w.fresnelS, w.fresnelC, w.logIntegral):
        assert fn(0) == 0


def test_names_latex_and_conversion():
    assert w.to_mathematica(w.sinIntegral(x)) == "SinIntegral[x]"
    assert w.to_mathematica(w.polyLog(2, x)) == "PolyLog[2, x]"
    got = w.from_mathematica("PolyLog[2, x] + Erfi[x] + LogIntegral[x]")
    assert got == w.polyLog(2, x) + w.erfi(x) + w.logIntegral(x)
    assert "\\operatorname{Si}" in w.latex(w.sinIntegral(x))
    assert "\\operatorname{Li}_{2}" in w.latex(w.polyLog(2, x))
    assert w.parse("cosIntegral(x)") == w.cosIntegral(x)


def test_catalogue_claims():
    cat = function_catalogue()
    for name in ("sinIntegral", "cosIntegral", "sinhIntegral", "coshIntegral", "logIntegral", "erfi", "fresnelS",
                 "fresnelC", "polyLog"):
        assert name in cat and cat[name]["kind"] == "special"
        assert cat[name]["evaluators"]["arb_real"] and not cat[name]["evaluators"]["codegen_real"]
    from wolfsymb import codegen
    with pytest.raises(Exception):
        codegen.compile([w.sinIntegral(w.symbol("y", real=True))], [w.symbol("y", real=True)])
    assert w.series(w.sinIntegral(x + r(1, 3)), x, 0, 2) is not None
    assert complex(w.evaluate(w.cosIntegral(r(1, 3) + w.I / 2), backend="arb", digits=15)) != 0


def test_domain_info():
    d = w.domain_info(w.logIntegral(x))
    assert any(e["kind"] == "undefined" for e in d.entries)
    d = w.domain_info(w.cosIntegral(x))
    assert any(e["kind"] == "cut" for e in d.entries)

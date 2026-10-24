"""Domain and branch metadata of retained expressions (GFX-CORE-006)."""

import json

import numpy as np

import wolfsymb as w
from wolfsymb import codegen

x, y, z = w.symbols("x y z")
r, I, pi = w.rational, w.I, w.pi
eps = r(1, 10 ** 30)


def entries(d, kind):
    return [e for e in d if e["kind"] == kind]


def num(e):
    b = w.evaluate(e, backend="arb", digits=25)
    return complex(float(b.real), float(b.imag) if b.imag else 0.0)


def test_denominator_of_the_retained_expression():
    d = w.domain_info(1 / (x - y), real=True)
    assert d.kinds() == ["denominator"] and d.conditions() == [w.ne(x - y, 0)]
    assert w.truth(d.mask(), {x: 1, y: 1}) is False and w.truth(d.mask(), {x: 1, y: 2}) is True


def test_real_logarithm_and_powers_in_the_real_view():
    d = w.domain_info(w.log(x), real=True)
    assert d.conditions() == [w.lt(0, x)] and entries(d, "realLog")[0]["provenance"] == "known"
    d = w.domain_info(w.sqrt(x) / w.log(x) + w.asin(y), real=True)
    assert set(d.kinds()) == {"realPower", "realLog", "denominator", "realInverse"}
    f = codegen.compile([d.mask()], [x, y])
    got = f(np.array([[-1.0, 0.0], [0.5, 0.0], [1.0, 0.0], [2.0, 2.0]])).ravel()
    assert got.tolist() == [0.0, 1.0, 0.0, 0.0]        # x < 0; fine; log(1) = 0 in a denominator; asin(2)


def test_principal_complex_log_and_sqrt_cuts_with_their_side():
    d = w.domain_info(w.log(z))
    cut = d.sets("cut")[0]
    assert w.truth(cut, {z: -1}) is True and w.truth(cut, {z: -1 + I / 10}) is False
    assert w.ne(z, 0) in d.conditions()                    # log(0) undefined
    assert "from Im > 0" in entries(d, "cut")[0]["note"]
    # the value on the cut is the limit from above
    assert abs(num(w.log(-2)) - num(w.log(-2 + eps * I))) < 1e-20
    assert abs(num(w.log(-2)) - num(w.log(-2 - eps * I))) > 6
    d = w.domain_info(w.sqrt(z))
    assert set(d.kinds()) == {"cut", "branchPoint"} and d.conditions() == []    # sqrt(0) = 0 is defined
    assert abs(num(w.sqrt(-4)) - num(w.sqrt(-4 + eps * I))) < 1e-20
    d = w.domain_info(z ** r(-1, 2))
    assert w.ne(z, 0) in d.conditions()


def test_polylog_side_conventions_match_the_values():
    d = w.domain_info(w.hpl(x, 0, 1))
    cut = [e for e in d if e["kind"] == "cut"][0]
    assert cut["provenance"] == "known" and "x + i0" in cut["note"]
    assert w.truth(cut["set"], {x: 2}) is True and w.truth(cut["set"], {x: r(1, 2)}) is False
    above, below, on = num(w.hpl(2 + eps * I, 0, 1)), num(w.hpl(2 - eps * I, 0, 1)), num(w.hpl(2, 0, 1))
    assert abs(on - above) < 1e-20 and abs(on - below) > 1                 # read at x + i0
    d = w.domain_info(w.mpl(y, 1, 2))
    assert sorted(w.to_text(s) for s in d.sets("branchPoint")) == ["eq(1, y)", "eq(2, y)"]
    assert {e["provenance"] for e in entries(d, "cut")} == {"candidate"}
    assert abs(num(w.mpl(3, 1, 2)) - num(w.mpl(3 + eps * I, 1, 2))) < 1e-20


def test_provenance_known_candidate_unknown():
    pw = w.piecewise([(0, w.le(x, 0))], default=w.log(x))
    d = w.domain_info(pw, real=True)
    assert entries(d, "realLog")[0]["provenance"] == "candidate"            # only where the branch is chosen
    assert entries(d, "boundary")[0]["set"] == w.eq(x, 0) and d.mask() == w.true
    d = w.domain_info(w.function("f", 1)(z) + w.diff(w.function("g", 1)(z), z))
    assert [e["provenance"] for e in entries(d, "unknown")] == ["unknown", "unknown"]
    d = w.domain_info(w.gamma(z) * w.zeta(z) + w.arg(z) + w.atan2(y, x) + w.floor(z))
    assert w.ne(z, 1) in d.conditions() and w.ne(z, 0) in d.conditions()
    assert w.or_(w.ne(y, 0), w.ne(x, 0)) in d.conditions() and w.eq(w.im(z), 0) in d.conditions()
    assert w.truth(d.sets("pole")[0], {z: -3}) is True and w.truth(d.sets("pole")[0], {z: r(-5, 2)}) is False
    n, p = w.symbol("n", integer=True), w.symbol("p", positive=True)
    d = w.domain_info(n * p)
    assert sorted(e["assumption"] for e in entries(d, "assumption")) == ["integer", "positive"]


def test_cancelled_restrictions_are_not_invented_and_sheets_are_principal():
    assert len(w.domain_info(x * (1 / x))) == 0                               # x/x = 1 when built
    assert len(w.domain_info(w.together((x ** 2 - 1) / (x - 1)))) == 0
    assert any("not recoverable" in n for n in w.domain_info(x).notes)
    # crossing the cut of arg: both sides principal, a jump of 2 pi, never a continued sheet
    d = w.domain_info(w.arg(z))
    assert w.truth(d.sets("cut")[0], {z: -1}) is True
    assert abs(num(w.arg(-1 + eps * I)) - num(w.arg(-1 - eps * I)) - 2 * np.pi) < 1e-20


def test_json_form():
    d = w.domain_info(w.log(x) / (x - y) + w.hpl(x, 0, 1), real=False)
    data = json.loads(json.dumps(d.to_json()))
    assert data["real"] is False and data["notes"]
    assert {"kind", "provenance", "note", "source"} <= set(data["entries"][0])
    assert any(e.get("condition") == "0 != x - y" for e in data["entries"])

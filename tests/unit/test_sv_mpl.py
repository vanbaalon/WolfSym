"""Single-valued multiple polylogarithms with arbitrary letters (cpp/polylog/svgpl, wolfsymb.sv_mpl)."""
import math

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb import citations, hpl_algebra, parse
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.hpl_algebra import sv_coefficients
from wolfsymb.sv_mpl import (sv_conjugate, sv_dz, sv_dzbar, sv_expand, sv_integrate, sv_map, sv_plane_integral, sv_series,
                             sv_shift)

P = {"a": "1/2+I/3", "b": "-2/3+I/5", "c": "7/5"}
Z, Z0 = "3/10+7/5*I", 0.3 + 1.4j
WORDS = ["a", "a,b", "b,a,0", "a,a,b", "0,a,b,c", "c,0,c", "2,-1,0,1", "c,1/2,0"]


def num(e, z=Z, **v):
    m = {parse(k): parse(x) for k, x in {**P, "z": z, **v}.items()}
    return complex(ws.evaluate(ws.substitute(parse(e) if isinstance(e, str) else e, m), backend="arb", digits=25))


def at(w):
    return f"{round(w.real * 10**9)}/10^9 + I*({round(w.imag * 10**9)}/10^9)"


def zero(e):
    return str(ws.zeta_reduce(ws.expand(ws.together(e)))) == "0"


def test_weight_two_formula():  # arXiv:1606.08807, with svmpl(1, b/a) = log|1 - a/b|^2 written in logs
    e = sv_expand(parse("svmpl(z,a,b)"), "zb")
    ref = parse("mpl(z,a,b) + mpl(z,a)*mpl(zb,conjugate(b)) + mpl(zb,conjugate(b),conjugate(a))"
                " + (svmpl(a-b,0) - svmpl(b,0))*mpl(zb,conjugate(a)) - (svmpl(a-b,0) - svmpl(a,0))*mpl(zb,conjugate(b))")
    assert zero(e - ref)


@pytest.mark.parametrize("w", WORDS)
def test_derivatives_conjugate_and_shifts(w):
    e = parse(f"svmpl(z,{w})")
    v = num(e)
    assert abs(v - num(sv_expand(e))) < 1e-20
    h = 1e-6
    fx = (num(e, at(Z0 + h)) - num(e, at(Z0 - h))) / (2 * h)
    fy = (num(e, at(Z0 + 1j * h)) - num(e, at(Z0 - 1j * h))) / (2 * h)
    assert abs((fx - 1j * fy) / 2 - num(sv_dz(e, "z"))) < 1e-8
    assert abs((fx + 1j * fy) / 2 - num(sv_dzbar(e, "z"))) < 1e-8
    assert abs(num(sv_conjugate(e, "z")) - v.conjugate()) < 1e-20
    for p in ("a", "1", "oo"):
        assert abs(num(sv_shift(e, "z", p)) - v) < 1e-20


def test_single_valued_around_all_letters():
    e = parse("svmpl(z,a,b,0,c)")
    vals = [num(e, at(3 * complex(math.cos(t), math.sin(t)))) for t in [math.pi * k / 24 for k in range(49)]]
    assert max(abs(x - y) for x, y in zip(vals, vals[1:])) < 0.2 * max(map(abs, vals)) and abs(vals[0] - vals[-1]) < 1e-8


def test_agrees_with_the_hpl_level():
    for w in ("0,0,1,1", "1,0,1"):
        f = parse(f"svmpl(z,{w})")
        assert zero(sv_dzbar(f, "z") - hpl_algebra.sv_dzbar(f, parse("z"), "G"))
        c = sv_coefficients(sv_expand(parse(f"svmpl(z,{w})")), parse("z"), "G")
        assert c == {tuple(int(t) for t in w.split(",")): 1}


def test_series():
    e = parse("svmpl(z,a,0,b)/(z - a)")
    for p, w in (("0", 1e-3 * (1 + 2j)), ("a", 0.5 + 1j / 3 + 1e-3 * (1 + 2j)), ("oo", 1e3 * (1 + 2j))):
        s = sv_series(e, "z", p, 3)
        l = {"0": w, "a": w - (0.5 + 1j / 3), "oo": 1 / w}[p]
        L = str(mp.nstr(2 * mp.log(abs(l)), 20))
        n, d = L.split(".")
        v = num(s, at(w), L=f"{n}{d}/10^{len(d)}")
        assert abs(v - num(e, at(w))) < 1e-5 * max(1, abs(v)), p


def test_primitives():
    for t in ("svmpl(z,a,0)/((z-1)^2*(conjugate(z)-2))", "z*svmpl(z,b)/(z-a)"):
        e = parse(t)
        assert abs(num(sv_dz(sv_integrate(e, "z"), "z")) - num(e)) < 1e-18
        assert abs(num(sv_dzbar(sv_integrate(e, "z", "zbar"), "z")) - num(e)) < 1e-18
    with pytest.raises(UnsupportedDomainError):
        sv_integrate(parse("svmpl(z,0)/(z - conjugate(z))"), "z")


def test_plane_integrals():
    d = "/((z^2-1)*(conjugate(z)^2-1))"
    assert zero(sv_plane_integral(parse("svmpl(z,0)" + d), "z"))            # odd under z -> 1/z
    assert zero(sv_plane_integral(parse("svmpl(z,0)^2" + d), "z") - parse("7*zeta(3)/2"))
    q = "/(z*conjugate(z)*(z-1)*(conjugate(z)-1))"
    assert zero(sv_plane_integral(parse("svmpl(z,0)*svmpl(z,1)" + q), "z") - parse("4*zeta(3)"))
    # the wheel with three spokes, int d^4x/pi^2 = int_{Im z > 0} d^2z/pi 4 (Im z)^2: 6 zeta(3)
    k4 = sv_plane_integral(parse("(svmpl(z,0,1)-svmpl(z,1,0))*(z-conjugate(z))" + q), "z")
    assert zero(k4 / 2 - parse("6*zeta(3)"))
    # against polar quadrature with a complex letter
    r = num(sv_plane_integral(parse("svmpl(z,0)*svmpl(z,b)" + q), "z"), b="-3/5+I/2")
    assert abs(r - 0.96553) < 1e-4
    for t in ("1" + q, "svmpl(z,0)/((z-1)*(conjugate(z)-1))"):
        with pytest.raises(UnsupportedDomainError) as e:
            sv_plane_integral(parse(t), "z")
        assert e.value.code == "E_DIVERGENT"


def test_map_and_citations():
    assert zero(sv_map(parse("polyLog(2,x) + zeta(3) + pi^2 + log(x)")) - parse("2*zeta(3) + svmpl(x,0) - svmpl(x,0,1)"))
    with citations.track() as c:
        sv_expand(parse("svmpl(z,a)"))
    assert "DelDuca2016multiRegge" in c.keys

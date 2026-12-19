"""Single-valued multiple polylogarithms with arbitrary letters (cpp/polylog/svgpl, wolfsymb.sv_mpl)."""
import math

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb import citations, hpl_algebra, parse
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.hpl_algebra import sv_coefficients
from wolfsymb.sv_mpl import (sv_conjugate, sv_convolve_log, sv_dz, sv_dzbar, sv_expand, sv_fibration, sv_integrate, sv_log, sv_map, sv_plane_integral,
                             sv_plane_integral_sv, sv_product, sv_regular_value, sv_series, sv_shift, sv_weight)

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


ALDAY = "svmpl(1,0,1,z/(z-1)) - svmpl(1,z/(z-1),1,1) - 2*zeta(3)"      # arXiv:2612.28047, eq. (2.8)


def test_expand_number_argument():
    f = parse(ALDAY)
    e = sv_expand(f)
    assert "svmpl(1" not in str(e)
    assert abs(num(e) - num(f)) < 1e-20
    assert abs(num(sv_expand(f, "zb"), zb="3/10-7/5*I") - num(f)) < 1e-20
    assert str(sv_expand(parse("svmpl(1,2,-1)"))) == str(parse("svmpl(1,2,-1)"))      # a constant stays


@pytest.mark.parametrize("t", [
    ALDAY, "svmpl(1,z)", "svmpl(1,1/z,0)", "svmpl(1,z,1,0)", "svmpl(1,1-z,0,1)", "svmpl(1-z,0,1,z)",
    "svmpl(z,z^2,0)", "svmpl(1,z,z^2,1,0)", "svmpl(2*z,z,0,1)", "svmpl(1,1-z,1+z,1,z)", "svmpl(1,z/(z-1),1,1,0,z)",
    "svmpl(z-1,0)^2*svmpl(1,z,1)", "svmpl(1/z,0,0,1)", "svmpl(1,a/z,b/z,0)", "conjugate(z)*svmpl(1,z,1,0)/(z-2)",
    "svmpl(conjugate(z),1,0,0)", "svhpl(1-z,0,1,1)", "svmpl(1,(z-a)/(z-1),b,1)"])
def test_fibration(t):
    f = parse(t)
    r = sv_fibration(f, "z")
    for at_z in (Z, "-13/10+I/7", "9/4-3/5*I"):
        v = num(f, at_z)
        assert abs(num(r, at_z) - v) < 1e-18 * max(1, abs(v)) + 1e-15, (at_z, r)
    assert zero(sv_fibration(r, "z") - r)


def test_fibration_refuses_nonlinear_letters():
    with pytest.raises(UnsupportedDomainError, match="not linear"):
        sv_fibration(parse("svmpl(1,a/z,z)"), "z")


def test_fibration_result_and_reduce():
    assert zero(sv_fibration(parse(ALDAY), "z") - parse("svmpl(z,1,0,0)"))
    assert zero(hpl_algebra.sv_reduce(parse(ALDAY), parse("z")) + parse("svhpl(z,1,0,0)"))


def test_plane_integral_external_point():
    e = parse("(svmpl(z,0)+svmpl(u,z)-svmpl(u,0))*svmpl(u,0)/((u-1)*conjugate(u))")
    assert zero(sv_plane_integral_sv(e, "u", "z") - parse("svmpl(z,1,0,0)"))
    for t in ("svmpl(u,z,0)*svmpl(u,0)/((u-1)*conjugate(u)*u)", "svmpl(u,z)*svmpl(u,1)/(u*(u-1)*conjugate(u))",
              "svmpl(u,z,1)*svmpl(u,0)/((u-z)*(u-1)*conjugate(u)*(conjugate(u)-conjugate(z)))"):
        o = dict(regularization="LogCutoff", coefficients=True)
        v, r = sv_plane_integral(parse(t), "u", **o), sv_plane_integral_sv(parse(t), "u", "z", **o)
        assert len(v) == len(r)
        for a, b in zip(v, r):
            assert "svmpl(1" not in str(b) and abs(num(a) - num(b)) < 1e-15


def test_log_cutoff():
    def cut(t):
        return sv_plane_integral(parse(t), "z", regularization="LogCutoff", coefficients=True)
    # int d^2z/pi over eps < |z| < 1/eps: 1/|z|^2 -> -4 l, log^2|z|^2/|z|^2 -> 2*2 int_0^{-l} (2 s)^2 ds = -16 l^3/3
    assert [str(c) for c in cut("1/(z*conjugate(z))")] == ["0", "-4"]
    assert [str(c) for c in cut("svmpl(z,0)^2/(z*conjugate(z))")] == ["0", "0", "0", "-16/3"]
    # 1/(|z|^2 |1-z|^2): (1/|z|^2 <1/|1-z|^2> ...): log at 0 and 1 (-2 l each), no finite part
    c = cut("1/(z*conjugate(z)*(z-1)*(conjugate(z)-1))")
    assert len(c) == 2 and zero(c[0]) and str(c[1]) == "-4"
    q = "svmpl(z,0)*svmpl(z,1)/(z*conjugate(z)*(z-1)*(conjugate(z)-1))"
    assert zero(cut(q)[0] - parse("4*zeta(3)")) and len(cut(q)) == 1
    with pytest.raises(UnsupportedDomainError) as e:
        cut("1/(z*conjugate(z))^2")
    assert e.value.code == "E_DIVERGENT"


def test_series_at_a_symbolic_letter():
    s = sv_series(parse("svmpl(u,0,1,z)"), "u", "z", 0, "0")      # the regularised value at u = z
    assert "svmpl(1" not in str(s)
    L = sv_series(parse("svmpl(u,0,1,z)"), "u", "z", 0, "L")
    w = 1e-7 * (1 + 1j)
    got = num(parse("svmpl(u,0,1,z)"), u=at(Z0 + w))
    l = int(round(2 * math.log(abs(w)) * 10**12))
    assert abs(num(L, L=f"{l}/10^12") - got) < 1e-5


def test_sv_log():
    for a in ("z", "0", "1", "-1", "5/2"):
        l = num(sv_log("u", a), u="7/10-2/5*I")
        x = {"z": Z0}.get(a) if a == "z" else float(mp.mpf(5) / 2 if a == "5/2" else a)
        assert abs(l - 2 * math.log(abs(0.7 - 0.4j - x))) < 1e-14


def test_cutoff_per_point_and_radii():
    o = dict(regularization="LogCutoff")
    f = parse("1/(z*conjugate(z))")
    assert {str(k): [str(c) for c in v] for k, v in sv_plane_integral(f, "z", coefficients="points", **o).items()} == {"0": ["-2"], "oo": ["-2"]}
    # eps r0 < |z| < 1/(eps r): -4 log(eps) - log(r0^2) - log(r^2); times log|z|^2: 2 ((l + k/2)^2 - (l + k0/2)^2)
    k = {"0": "k0", "oo": "k"}
    c = sv_plane_integral(f, "z", coefficients=True, log_radii=k, **o)
    assert len(c) == 2 and zero(c[0] - parse("-k0-k")) and str(c[1]) == "-4"
    c = sv_plane_integral(parse("svmpl(z,0)/(z*conjugate(z))"), "z", coefficients=True, log_radii=k, **o)
    assert len(c) == 2 and zero(c[0] - parse("(k^2-k0^2)/2")) and zero(c[1] - parse("2*(k-k0)"))
    c = sv_plane_integral(parse("svmpl(z,0)^2/(z*conjugate(z))"), "z", log_radii=k, **o)      # log^3
    assert zero(c - parse("-(k^3+k0^3)/3"))
    g = parse("svmpl(z,0)^2/(z*conjugate(z)*(z-1)*(conjugate(z)-1))")
    p = sv_plane_integral(g, "z", coefficients="points", **o)
    t = sv_plane_integral(g, "z", coefficients=True, **o)
    for q in range(1, len(t)):
        assert zero(t[q] - sum((v[q - 1] for v in p.values() if len(v) >= q), parse("0")))
    for bad in (dict(log_radii=k), dict(coefficients="points"), dict(coefficients="points", log_radii=k, **o)):
        with pytest.raises(ValueError):
            sv_plane_integral(f, "z", **bad)


def test_world_sheet_w3():
    """The order g world-sheet integral with log(eps_i^2) = kappa_i is W_3 of arXiv:2612.28047, eq. (2.14)."""
    l0, lz, l1 = (str(sv_log("u", a)) for a in ("0", "z", "1"))
    f = parse(f"s*({l0})*({lz}) - (s+t)*({l0})*({l1}) + t*({lz})*({l1})")
    e = sv_dz(f, "u") * sv_dzbar(f, "u") / 4
    k = {"0": "svmpl(z,1)-svmpl(z,0)", "z": "svmpl(z,0)+svmpl(z,1)", "1": "svmpl(z,0)-svmpl(z,1)"}
    w3 = parse("s^2*(svmpl(z,0,0,0) - (svmpl(z,0,0,1)+svmpl(z,1,0,0))/2) + t^2*(svmpl(z,1,1,1) - (svmpl(z,0,1,1)+svmpl(z,1,1,0))/2)"
               " - (s+t)*(s*svmpl(z,0,1,0) + t*svmpl(z,1,0,1)) + 2*s^2*zeta(3)")
    r = sv_plane_integral_sv(e, "u", "z", regularization="LogCutoff", log_radii=k)
    assert zero(r - w3)


def test_simple_pole_path_agrees_with_the_general_one():
    """A double pole sends the sum through the general primitive; simple poles are integrated directly."""
    g = parse("svmpl(u,0)/((u-2)^2*(conjugate(u)+3))")
    o = dict(regularization="LogCutoff", coefficients=True)
    for t in ("svmpl(u,0)*svmpl(u,z)^2*(s+2*svmpl(z,0))/((u-1)*(conjugate(u)-conjugate(z)))", "svmpl(u,1,z)/(u*(u-z)*conjugate(u)*(conjugate(u)-1))",
              "(s*u+t)*svmpl(u,z)*svmpl(u,1)/((u^2-1)*(2*conjugate(u)-3))"):
        f = parse(t)
        a, b, c = (sv_plane_integral_sv(x, "u", "z", **o) for x in (f, f + g, g))
        for i in range(max(map(len, (a, b, c)))):
            d = [x[i] if i < len(x) else parse("0") for x in (a, b, c)]
            x, y, w = (num(v, s="7/11", t="-5/13") for v in d)       # the constants may be written differently
            assert abs(x + w - y) < 1e-14 * (1 + abs(y)), (t, i)


def _density(k, v="v"):
    """l_k Q of the order g saddle, arXiv:2612.28047 appendix B."""
    l = [sv_log(v, p) for p in ("0", "z", "1")]
    g = {(0, 1): parse("s"), (1, 2): parse("t"), (0, 2): parse("-s-t")}
    q = sum((c * (sv_dz(l[a], v) * sv_dzbar(l[b], v) + sv_dz(l[b], v) * sv_dzbar(l[a], v)) for (a, b), c in g.items()), parse("0")) / 2
    return l[k] * q


def test_convolution():
    # 1/|v|^2: angular average, 2 log^2|u| = svmpl(u,0,0); cutoff eps r0 at 0: + (-k0) log|u|^2
    assert zero(sv_convolve_log(parse("1/(v*conjugate(v))"), "v", "u") - parse("svmpl(u,0,0)"))
    assert zero(sv_convolve_log(parse("1/(v*conjugate(v))"), "v", "u", log_radii={"0": "k0"}) - parse("svmpl(u,0,0) - k0*svmpl(u,0)"))
    for k in range(3):
        c = sv_convolve_log(_density(k), "v", "u")
        assert "svmpl(1" not in str(c)
        for u in ("-4/5+3/7*I", "11/5+2/3*I"):
            x, y = (num(e, s="7/11", t="-5/13", u=u) for e in (sv_dzbar(sv_dz(c, "u"), "u"), _density(k, "u")))
            assert abs(x - y) < 1e-14 and abs(y) > 1e-3
        for p in ("0", "z", "1", "oo"):          # no pure log at the punctures, no constant at infinity
            e = sv_series(c, "u", p, 0, "L")
            e = ws.substitute(ws.expand(sv_fibration(e, "z")), {parse("u"): parse("0")}) if p == "0" else e
            lead = ws.expand(sv_fibration(e, "z"))
            f = [num(lead, s="7/11", t="-5/13", L=x, u=u) for x in ("0", "1", "-1", "2", "-2")
                 for u in [{"0": "0", "z": Z, "1": "1", "oo": "1"}[p]]]
            # interpolation of the polynomial of degree 4 in L
            first = (8 * (f[1] - f[2]) - (f[3] - f[4])) / 12
            assert abs(f[0] if p == "oo" else first) < 1e-10, (k, p)


def test_regular_values():
    for p in ("0", "z", "1", "2"):
        e = parse("svmpl(u,0,z)*svmpl(u,1) + 3*svmpl(u,z,1,0)")
        r = sv_regular_value(e, "u", p)
        assert p == "2" or "svmpl(1" not in str(r)          # numbers such as svmpl(1, 0, 1/2) stay
        s = num(ws.substitute(sv_series(e, "u", p, 0, "0"), {parse("u"): parse(p)}))
        assert abs(num(r) - s) < 1e-15, p
    assert abs(num(sv_regular_value(parse("svmpl(u,z,1)"), "u", "oo")) - num(sv_series(parse("svmpl(u,z,1)"), "u", "oo", 0, "0"))) < 1e-15
    assert zero(sv_regular_value(parse("u*svmpl(u,0,1)/(u-3)"), "u", "1") + sv_regular_value(parse("svmpl(u,0,1)"), "u", "1") / 2)


def test_product_shuffle_and_weight():
    a = parse("c1*svmpl(z,0,1) + c2*svmpl(z,1) + x/(x+1)")
    b = parse("(c3 + c4)*svmpl(z,a) + zeta(3)*svmpl(z,0)")
    p = sv_product(a, b)
    v = dict(c1="1/3", c2="2", c3="-5/7", c4="1/9", x="3")
    assert abs(num(p, **v) - num(a, **v) * num(b, **v)) < 1e-14
    assert "svmpl(z, 0)^2" not in str(p) and zero(sv_product(a, b) - hpl_algebra.sv_shuffle(a * b))
    assert str(hpl_algebra.sv_shuffle(parse("svhpl(z,0)*svhpl(z,1)"))) == "svhpl(z, 0, 1) + svhpl(z, 1, 0)"
    w = sv_weight(p)
    assert set(w) == {1, 2, 3, 4, 5, 6} and zero(sum(w.values(), parse("0")) - p)
    assert {k: str(x) for k, x in sv_weight(parse("pi^2*x + 3")).items()} == {0: "3", 2: "pi^2 * x"}
    with pytest.raises(UnsupportedDomainError):
        sv_weight(parse("sin(x)"))


def test_guide_tutorial():
    import pathlib
    import re
    text = (pathlib.Path(__file__).parents[2] / "docs_external/reference/guide-worldsheet-saddle.md").read_text()
    env = {}
    lines = re.search(r"```python\n(.*?)```", text, re.S).group(1).strip().splitlines()
    exec("\n".join(lines[:-1]), env)
    assert eval(lines[-1].split("#")[0], env) == ([3], [[4], [4], [4]])

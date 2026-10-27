"""Exact algebraic numbers (core plan C1a): root objects, minimal polynomials, root_reduce, solve and roots."""
import random

import pytest

import wolfsymb as w
from wolfsymb import _core, api, script
from wolfsymb.algebraic import (to_algnum, algebraic_compare, algebraic_sign, from_cbor, is_root, minimal_polynomial, root,
                                root_n, root_reduce, roots, to_cbor, to_facet, to_mathematica, verify_root)
from wolfsymb.errors import UnsupportedDomainError

x = w.symbol("x")


def run(text):
    from io import StringIO
    buf = StringIO()
    script.Interpreter(out=buf, echo=True).run(text, "t")
    return [ln.strip() for ln in buf.getvalue().splitlines() if ln.strip() and not ln.lstrip().startswith("»")]


def test_solve_cubic_no_longer_crashes():
    out = run("print(solve(x^3 + x + 1 = 0, x))")[-1]
    assert out.count("->") == 3


def test_cubic_radicals_are_roots():
    p = x**3 + x + 1
    rs = roots(p, x)
    assert len(rs) == 3 and all(verify_root(p, r) for r, _ in rs)
    assert all(not is_root(r) for r, _ in rs)          # Cardano radicals by default


def test_radicals_false_gives_root_objects():
    rs = roots(x**4 + x + 1, x, radicals=False)
    assert len(rs) == 4 and all(is_root(r) for r, _ in rs)
    assert run('print(solve(x^3 + x + 1 = 0, x, "radicals" -> false))')[-1].count("root(") == 3


def test_quintic_gives_roots_in_mathematica_order():
    rs = [r for r, _ in roots(x**5 - x + 1, x)]
    assert all(is_root(r) for r in rs) and len(rs) == 5
    assert to_mathematica(rs[0]) == "Root[#^5-#+1&, 1]"
    assert to_facet(rs[0]) == "root(x^5 - x + 1, 1)"
    assert algebraic_sign(rs[0]) < 0                       # one real root, first
    for k in (1, 2, 3, 4):
        assert root_n(rs[k]).imag != "0"
    assert root_n(rs[1], 10)._im < 0 < root_n(rs[2], 10)._im       # negative imaginary part first


def test_minimal_polynomial():
    assert str(minimal_polynomial(w.parse("sqrt(2) + sqrt(3)"), x)) == "x^4 - 10 * x^2 + 1"
    assert str(minimal_polynomial(w.parse("3/5"), x)) == "5 * x - 3"
    assert str(minimal_polynomial(w.parse("2^(1/3)"), x)) == "x^3 - 2"
    assert str(minimal_polynomial(w.parse("(1 + I)/sqrt(2)"), x)) == "x^4 + 1"
    with pytest.raises(UnsupportedDomainError):
        minimal_polynomial(w.parse("pi"), x)
    with pytest.raises(UnsupportedDomainError):
        minimal_polynomial(w.parse("sqrt(y)"), x)


def test_root_reduce():
    assert root_reduce(root(x**2 - 2, 2) - w.parse("sqrt(2)")) == 0
    assert root_reduce(w.parse("1/(1 + sqrt(2))")) == w.parse("sqrt(2) - 1")
    r = root(x**3 - 2, 1)
    assert root_reduce(r**3) == 2
    r5 = root(x**5 - x + 1, 1)
    assert is_root(root_reduce(r5**2 + 1))
    # symbols stay, algebraic parts reduce
    assert root_reduce(w.parse("y*(sqrt(2) + 1)*(sqrt(2) - 1)")) == w.symbol("y")


def test_arithmetic_identities():
    s2, s3 = w.parse("sqrt(2)"), w.parse("sqrt(3)")
    assert root_reduce((s2 + s3) * (s3 - s2)) == 1
    assert root_reduce((s2 + s3) ** 2 - 5 - 2 * s2 * s3) == 0
    r = root(x**5 - x + 1, 1)
    assert root_reduce(r**5 - r + 1) == 0
    assert root_reduce(r / r) == 1


def test_sign_and_comparison():
    phi = w.parse("(1 + sqrt(5))/2")
    assert algebraic_sign(phi - w.rational(1618033988, 1000000000)) == 1
    assert algebraic_sign(phi - w.rational(1618033989, 1000000000)) == -1
    assert algebraic_compare(w.parse("sqrt(2) + sqrt(3)"), w.parse("sqrt(5 + 2*sqrt(6))")) == 0
    assert algebraic_compare(w.parse("sqrt(2)"), w.parse("3/2")) == -1
    with pytest.raises(UnsupportedDomainError):
        algebraic_sign(w.parse("I"))


def test_re_im_conjugate_via_reduce():
    a = _core.AlgNum.root(["1", "-1", "0", "0", "0", "1"], 2)
    assert a.conj().equals(_core.AlgNum.root(["1", "-1", "0", "0", "0", "1"], 3))
    assert a.im().sign() < 0 and a.re().sign() != 0


def test_cbor_round_trip():
    for k in range(1, 6):
        r = root(x**5 - x + 1, k)
        assert from_cbor(to_cbor(r)) == r
        assert _core.deserialize(_core.serialize(r)) == r         # as a kernel expression
        e = r * 2 + 1
        assert _core.deserialize(_core.serialize(e)) == e


def test_root_canonical_form():
    assert root(x**2 - 2, 2) == root(3 * x**2 - 6, 2)
    assert root(x**5 - x + 1, 1) == root((x**5 - x + 1) * (x**2 - 7), 2)
    assert root(x**2 - 4, 2) == 2        # a rational root comes back as a number


def test_script_names():
    assert run("print(minimalPolynomial(sqrt(2) + sqrt(3), x))")[-1] == "x^4 - 10 * x^2 + 1"
    assert run("print(rootReduce(root(x^2 - 2, 2) - sqrt(2)))")[-1] == "0"
    assert run("print(root(x^5 - x + 1, 1))")[-1] == run("print(root(1, 1, -1, 0, 0, 0, 1))")[-1]
    assert run("print(N(root(x^5 - x + 1, 1), 10))")[-1].startswith("-1.167303978")
    assert len(run("print(roots(x^5 - x + 1, x))")) == 1


def test_solve_systems_with_algebraic_values():
    out = run("print(solve({x^3 + y = 1, y - x = 2}, {x, y}))")[-1]
    assert out.count("x ->") == 3


def test_factor_options():
    from wolfsymb.errors import WolfSymbError
    assert run("print(factor(x^4 + 1, mmaRule(GaussianIntegers, true)))")[-1] == "(x^2 - I) * (x^2 + I)"
    assert run("print(factor(x^4 + 1, mmaRule(Extension, sqrt(2))))")[-1] == "(x^2 - sqrt(2) * x + 1) * (x^2 + sqrt(2) * x + 1)"


def test_dsolve_system_is_a_coded_error():
    from wolfsymb.errors import WolfSymbError
    # constant coefficients: solved (core plan C7b)
    assert run("print(dsolve({diff(x(t), t) = y(t), diff(y(t), t) = -x(t)}, {x(t), y(t)}, x(0) = 1, y(0) = 0))")[-1] \
        == "{x(t) = cos(t), y(t) = -sin(t)}"
    # a coefficient depending on t: still a coded error
    with pytest.raises(WolfSymbError) as e:
        run("print(dsolve({diff(x(t), t) = t*y(t), diff(y(t), t) = -x(t)}, {x(t), y(t)}))")
    assert e.value.code == "E_UNSUPPORTED_DOMAIN"


def _random_irreducible(rng, deg):
    while True:
        cs = [rng.randint(-9, 9) for _ in range(deg)] + [rng.choice([1, 1, 2, 3])]
        if cs[0] == 0:
            continue
        p = api.number(0)
        for k, c in enumerate(cs):
            p = p + c * x**k
        f = api.factor(p)
        if f.kind != "mul" and not (f.kind == "pow"):
            return p, cs


@pytest.mark.parametrize("deg", range(2, 13))
def test_solve_random_irreducible(deg):
    rng = random.Random(1000 + deg)
    for _ in range(2 if deg > 8 else 4):
        p, cs = _random_irreducible(rng, deg)
        rs = [r for r, _m in roots(p, x)]
        assert len(rs) == deg
        for r in rs:
            assert verify_root(p, r)                          # exact substitution in the field Q(r)
        for i in range(deg):                                    # distinct, and in root order
            for j in range(i + 1, deg):
                assert not to_algnum(rs[i]).equals(to_algnum(rs[j]))
        if deg >= 5:
            assert all(is_root(r) for r in rs)
            assert len({str(r) for r in rs}) == deg
        # the script path agrees
        text = " + ".join(f"({c})*x^{k}" for k, c in enumerate(cs))
        out = run(f"print(solve({text} = 0, x))")[-1]
        assert out.count("x ->") == deg


# ---------------------------------------------------------------- printing and round trip

def _quintic():
    return root(x**5 - x + 1, 1)


def test_str_shows_polynomial_and_index():
    r = _quintic()
    assert str(r) == "root(x^5 - x + 1, 1)" == repr(r) == to_facet(r)
    assert str(root(3 * x**4 - 5 * x**2 + 2 * x + 1, 1)) == "root(3*x^4 - 5*x^2 + 2*x + 1, 1)"
    assert api.to_text(r, "latex") == r"\operatorname{root}\left(x^{5} - x + 1, 1\right)"


def test_placeholder_avoids_user_symbols():
    r = _quintic()
    assert str(r + x) == "x + root(y^5 - y + 1, 1)"
    y = w.symbol("y")
    assert str(r + x + y).count("root(z^5 - z + 1, 1)") == 1
    assert "y^{5} - y + 1" in api.to_text(r + x, "latex")


def test_internal_representation_unchanged():
    r = _quintic()
    assert api.to_text(r, "strict") == "root(1, 1, -1, 0, 0, 0, 1)"
    assert from_cbor(to_cbor(r)) == r
    assert is_root(r) and to_algnum(r) is not None


@pytest.mark.parametrize("make", [
    lambda: _quintic(),
    lambda: 2 * _quintic() + 1,
    lambda: _quintic() + x,
    lambda: [_quintic(), root(x**3 - 2, 2) * x],
    lambda: [r for r, _m in roots(x**5 - x + 1, x)],
])
def test_print_parse_round_trip_api(make):
    e = make()
    items = list(e) if isinstance(e, (list, tuple)) else [e]
    for it in items:
        assert api.parse(str(it)) == it


def test_round_trip_user_variable_named_x():
    e = _quintic() + x
    assert api.parse(str(e)) == e
    assert api.parse("root(x^5 - x + 1, 1) + x") == e


def test_script_prints_and_reads_roots():
    out = run("print(root(x^5 - x + 1, 1))\nprint(2*root(x^5 - x + 1, 1) + 1)")
    assert "root(x^5 - x + 1, 1)" in out
    assert "2 * root(x^5 - x + 1, 1) + 1" in out
    again = run("print(root(y^5 - y + 1, 1) + x)")
    assert "x + root(y^5 - y + 1, 1)" in again


def test_solve_output_round_trips():
    out = run('print(solve(x^5 - x + 1 = 0, x))')[-1]
    assert "root(x^5 - x + 1, 1)" in out and "root(1, " not in out
    assert run("print(" + out + ")")[-1] == out   # the printed list of rules reads back and prints identically


def test_mathematica_printer_uses_root():
    e = 2 * _quintic() + x
    assert api.to_mathematica(e) == "x + 2*Root[#^5-#+1&, 1]"
    assert to_mathematica(e) == api.to_mathematica(e)


def test_root_n_high_precision_newton_path():
    """N[root, 2000] for a real root of degree >= 3 goes through interval Newton (W6-5): the value satisfies the polynomial."""
    import mpmath
    from wolfsymb import algebraic as al, parse, symbols
    x, = symbols("x")
    for f, k, cs in (("x^5 - x + 1", 1, [1, -1, 0, 0, 0, 1]), ("x^3 - 2", 1, [-2, 0, 0, 1]), ("x^4 - 3*x^2 + x - 7", 2, [-7, 1, -3, 0, 1])):
        b = al.root_n(al.root(parse(f), k, x), 2000)
        with mpmath.workdps(2030):
            z = mpmath.mpf(str(b.real))
            assert abs(sum(c * z**i for i, c in enumerate(cs))) < mpmath.mpf(10) ** -1990
    assert str(al.root_n(al.root(parse("x^3 - 2"), 1, x), 30)).startswith("1.2599210498948731647672")


def test_root_order_equal_real_parts_by_abs_imaginary():
    """Mathematica's Root order for non-real roots with equal real parts: |Im| increasing, the member of a conjugate
    pair with negative imaginary part first (Root[#^4 + 5 #^2 + 5 &, k] is -1.18 I, 1.18 I, -1.90 I, 1.90 I)."""
    from wolfsymb.algebraic import root, to_algnum
    got = [tuple(round(float(v), 4) for v in to_algnum(root([5, 0, 5, 0, 1], k)).enclosure(10)[:2]) for k in range(1, 5)]
    assert got == [(0.0, -1.1756), (0.0, 1.1756), (0.0, -1.9021), (0.0, 1.9021)]

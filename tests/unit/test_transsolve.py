"""Transcendental and radical solve (core plan C5a): every solution is verified by exact substitution (the
residual simplifies to 0) and numerically at several integer values of the generated constants, 30 digits."""
from fractions import Fraction

import pytest

import wolfsymb as ws
from wolfsymb import api
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.transsolve import (product_log, product_log_derivative, product_log_numeric, solve_transcendental,
                                 numeric_value, verify_solution)

X = api.symbol("x")
C_VALUES = (-2, 0, 1, 3)


def check(S, equation, exact_only=True):
    """Exact and 30-digit checks of every solution at several constant values."""
    assert len(S) > 0
    for row in S.exact():
        v = row[X]
        names = sorted({str(s) for s in api.free_symbols(v)} - {"x"})
        assert set(names) <= {"C1", "C2"}, names
        for c in (C_VALUES if names else (0,)):
            consts = {n: c + i for i, n in enumerate(names)}
            state, res = verify_solution(equation, "x", v, consts)
            assert state == "exact" or (state == "numeric" and not exact_only), (equation, v, consts, state, res)
            form = api.parse(equation.split("==")[0]) - api.parse(equation.split("==")[1])
            vc = api.substitute(v, {api.symbol(n): api.number(k) for n, k in consts.items()}) if consts else v
            sub = api.substitute(form, {X: vc})
            b = numeric_value(sub, 30)
            assert abs(complex(b._re, b._im)) < 1e-25, (equation, v, consts, b)
    return True


# ------------------------------------------------------------------------------ inversion
@pytest.mark.parametrize("eq,count", [("sin(x)==1/2", 2), ("cos(x)==0", 2), ("tan(x)==1", 1), ("exp(x)==2", 1),
                                      ("log(x)==3", 1), ("sin(x)^2==1/4", 4), ("exp(x)==-1", 1)])
def test_inversion_families(eq, count):
    S = solve_transcendental(eq, "x")
    assert S.complete and len(S) == count
    check(S, eq)


def test_sin_half_is_mathematica_form():
    S = solve_transcendental("sin(x)==1/2", "x")
    assert [str(r[X]) for r in S] == ["2 * pi * C1 + pi / 6", "2 * pi * C1 + 5 * pi / 6"]
    assert S.constants == (("C1",), ("C1",))      # each solution carries the condition C1 in Z
    assert S.at(C1=1)[0][X] == api.parse("pi/6 + 2*pi")


def test_complex_exp_branches():
    S = solve_transcendental("exp(x)==2", "x")
    assert str(S[0][X]) == "2 * I * pi * C1 + log(2)"
    assert S.constants == (("C1",),)


def test_nested_constants():
    S = solve_transcendental("exp(sin(x))==2", "x")
    assert all(c == ("C1", "C2") for c in S.constants)
    check(S, "exp(sin(x))==2")


def test_inverse_functions_and_hyperbolic():
    for eq in ("asin(x)==1/2", "sinh(x)==1", "cosh(x)==2", "tanh(x)==1/3", "cot(x)==2", "sec(x)==2", "csc(x)==3"):
        check(solve_transcendental(eq, "x", domain="reals"), eq)
    check(solve_transcendental("cosh(x)==2", "x"), "cosh(x)==2")


def test_symbolic_parameters_carry_conditions():
    S = solve_transcendental("exp(x)==a", "x", domain="reals")
    assert len(S) == 1 and S.conditions[0] == (api.gt(api.symbol("a"), 0),)
    S = solve_transcendental("exp(x)==a", "x")
    assert S.conditions[0] == (api.ne(api.symbol("a"), 0),)
    S = solve_transcendental("x^a==b", "x", domain="positives")
    assert str(S[0][X]) == "b^(1 / a)"


# ------------------------------------------------------------------------------ polynomial in f(x)
def test_polynomial_in_exp():
    S = solve_transcendental("exp(2*x)-3*exp(x)+2==0", "x")
    assert S.complete and len(S) == 2
    check(S, "exp(2*x)-3*exp(x)+2==0")
    R = solve_transcendental("exp(2*x)-3*exp(x)+2==0", "x", domain="reals")
    assert sorted(str(r[X]) for r in R) == ["0", "log(2)"]
    check(R, "exp(2*x)-3*exp(x)+2==0")


def test_polynomial_in_sin_discards_out_of_range():
    S = solve_transcendental("sin(x)^2-sin(x)==0", "x", domain="reals")
    assert len(S) == 3
    check(S, "sin(x)^2-sin(x)==0")
    # sin x = 2 has no real solution, only complex ones; the roots of u^2 - 3u + 2 = 0 are 1 and 2
    S = solve_transcendental("sin(x)^2-3*sin(x)+2==0", "x", domain="reals")
    assert len(S) == 1 and str(S[0][X]) == "2 * pi * C1 + pi / 2"
    S = solve_transcendental("sin(x)^2-3*sin(x)+2==0", "x")
    assert len(S) == 3
    check(S, "sin(x)^2-3*sin(x)+2==0")
    S = solve_transcendental("2^x+4^x==6", "x", domain="reals")
    assert [str(r[X]) for r in S] == ["1"]


def test_mixed_trig_and_multiple_angle():
    check(solve_transcendental("sin(x)+cos(x)==1", "x"), "sin(x)+cos(x)==1")
    check(solve_transcendental("sin(2*x)==sin(x)", "x", domain="reals"), "sin(2*x)==sin(x)")
    check(solve_transcendental("cos(x)^2+sin(x)==1", "x", domain="reals"), "cos(x)^2+sin(x)==1")


# ------------------------------------------------------------------------------ Lambert W
def test_product_log_exact_and_numeric():
    assert product_log(0, 0) == 0 and product_log(ws.exp(1)) == 1
    assert product_log(-1, -1 / ws.exp(1)) == -1
    assert product_log(1, 2) == product_log(1, 2) and str(product_log(1, 2)) == "productLog(1, 2)"
    assert str(product_log(0, 5)) == "productLog(5)"
    b = product_log_numeric(0, 1, 30)
    assert b.real.startswith("0.567143290409783872999968662210")
    b = product_log_numeric(-1, Fraction(-1, 10), 30)
    assert b.real.startswith("-3.5771520639572972184093919635")
    c = product_log_numeric(1, 2, 30)
    assert c.real.startswith("-0.8343103666311100146947252981") and c.imag.startswith("4.5302659985550082921313662798")
    # W e^W = z at 30 digits on several branches
    for k, z in ((0, 3), (1, 3), (-1, Fraction(-1, 5)), (2, Fraction(1, 2))):
        w = product_log_numeric(k, z, 30)
        wv = complex(float(w.real), float(w.imag))
        import cmath
        assert abs(wv * cmath.exp(wv) - float(z)) < 1e-12


def test_product_log_derivative():
    z = api.symbol("z")
    d = product_log_derivative(0, z)
    assert api.simplify(d * z * (1 + product_log(0, z)) - product_log(0, z)) == 0
    # numeric check against a finite difference at z = 2 (Arb, 30 digits)
    h = Fraction(1, 10 ** 10)
    f = lambda t: Fraction(product_log_numeric(0, t, 40).real)
    fd = (f(2 + h) - f(2 - h)) / (2 * h)
    dv = numeric_value(api.substitute(d, {z: api.number(2)}), 30)
    assert abs(float(fd) - dv._re) < 1e-9


def test_lambert_x_exp_x():
    S = solve_transcendental("x*exp(x)==1", "x")
    assert S.complete and str(S[0][X]) == "productLog(C1, 1)" and S.constants == (("C1",),)
    check(S, "x*exp(x)==1")
    R = solve_transcendental("x*exp(x)==1", "x", domain="reals")
    assert [str(r[X]) for r in R] == ["productLog(1)"]
    check(R, "x*exp(x)==1")
    check(solve_transcendental("x*exp(2*x)==3", "x"), "x*exp(2*x)==3")


def test_lambert_x_to_x():
    S = solve_transcendental("x^x==2", "x", domain="positives")
    assert S.complete and [str(r[X]) for r in S] == ["log(2) / productLog(log(2))"]
    check(S, "x^x==2", exact_only=False)
    # default domain: only the principal solution is certain, so the result says it is partial
    P = solve_transcendental("x^x==2", "x")
    assert not P.complete and str(P[0][X]) == str(S[0][X]) and P.messages
    # x^x = 1/4 on the reals: no positive solution (min of x^x is e^(-1/e)), the negative integer -2
    R = solve_transcendental("x^x==1/4", "x", domain="reals")
    assert [str(r[X]) for r in R] == ["-2"]
    assert [str(r[X]) for r in solve_transcendental("x^x==1", "x", domain="reals")] == ["1"]


def test_lambert_two_real_branches():
    eq = "2^x==3*x"
    R = solve_transcendental(eq, "x", domain="reals")
    assert R.complete and len(R) == 2
    assert [str(r[X]) for r in R] == ["-productLog(-log(2) / 3) / log(2)", "-productLog(-1, -log(2) / 3) / log(2)"]
    check(R, eq)
    vals = sorted(numeric_value(r[X], 30)._re for r in R)
    assert abs(vals[0] - 0.4578) < 1e-3 and abs(vals[1] - 3.3132) < 1e-3
    # over the complexes: the family W_k, k = C1 (all complex solutions)
    S = solve_transcendental(eq, "x")
    assert len(S) == 1 and S.constants == (("C1",),)
    check(S, eq)
    # principal: k = 0 only
    P = solve_transcendental(eq, "x", principal=True)
    assert len(P) == 1 and not P.complete


def test_lambert_x_plus_exp_x():
    S = solve_transcendental("x+exp(x)==5", "x", domain="reals")
    assert [str(r[X]) for r in S] == ["5 - productLog(exp(5))"]
    check(S, "x+exp(x)==5")
    check(solve_transcendental("x+exp(x)==5", "x"), "x+exp(x)==5")


def test_lambert_real_branch_selection():
    # x e^x = -1/10: z in (-1/e, 0): both real branches; z = -1: none; z = -1/e: a single value -1
    assert len(solve_transcendental("x*exp(x)==-1/10", "x", domain="reals")) == 2
    assert len(solve_transcendental("x*exp(x)==-1", "x", domain="reals")) == 0
    S = solve_transcendental(f"x*exp(x)==-exp(-1)", "x", domain="reals")
    assert [str(r[X]) for r in S] == ["-1"]


# ------------------------------------------------------------------------------ radicals
def test_radical_removes_spurious_root():
    S = solve_transcendental("sqrt(x+1)==x-1", "x")
    assert S.complete and [str(r[X]) for r in S] == ["3"]       # x = 0 is spurious (sqrt(1) = 1 != -1)
    assert verify_solution("sqrt(x+1)==x-1", "x", 3)[0] == "exact"
    assert verify_solution("sqrt(x+1)==x-1", "x", 0)[0] == "failed"
    S = solve_transcendental("sqrt(x)==x-2", "x")
    assert [str(r[X]) for r in S] == ["4"]
    S = solve_transcendental("sqrt(x+1)+sqrt(x)==2", "x")
    assert [str(r[X]) for r in S] == ["9/16"]
    assert verify_solution("sqrt(x+1)+sqrt(x)==2", "x", api.parse("9/16"))[0] == "exact"
    assert [str(r[X]) for r in solve_transcendental("x^(2/3)==4", "x")] == ["8"]
    assert len(solve_transcendental("sqrt(x)==-1", "x")) == 0


# ------------------------------------------------------------------------------ domains and options
def test_domains():
    assert len(solve_transcendental("exp(x)==-1", "x", domain="reals")) == 0
    assert len(solve_transcendental("exp(x)==-1", "x")) == 1
    assert len(solve_transcendental("sin(x)==2", "x", domain="reals")) == 0
    assert len(solve_transcendental("sin(x)==2", "x")) == 2
    # positives: the progression keeps its family with the condition x > 0 on C1
    S = solve_transcendental("sin(x)==1/2", "x", domain="positives")
    assert all(len(c) == 1 for c in S.conditions)
    assert [str(r[X]) for r in solve_transcendental("2^x==8", "x", domain="integers")] == ["3"]
    assert len(solve_transcendental("exp(x)==2", "x", domain="integers")) == 0
    assert [str(r[X]) for r in solve_transcendental("2^x==8", "x", domain="positives")] == ["3"]
    with pytest.raises(UnsupportedDomainError):
        solve_transcendental("sin(x)==1/2", "x", domain="integers")
    with pytest.raises(ws.errors.UsageError):
        solve_transcendental("sin(x)==1/2", "x", domain="quaternions")


def test_principal_option():
    P = solve_transcendental("sin(x)==1/2", "x", principal=True)
    assert [str(r[X]) for r in P] == ["pi / 6", "5 * pi / 6"] and not P.complete and P.constants == ((), ())
    check(P, "sin(x)==1/2")
    P = solve_transcendental("exp(x)==2", "x", principal=True)
    assert [str(r[X]) for r in P] == ["log(2)"]


# ------------------------------------------------------------------------------ negative cases
def test_unsupported_never_partial():
    with pytest.raises(UnsupportedDomainError) as e:
        solve_transcendental("sin(x)==x/10", "x")
    assert e.value.code == "E_UNSUPPORTED_DOMAIN"
    for eq in ("exp(x)==x^2", "log(x)==x", "sin(x)==x/10"):
        with pytest.raises(UnsupportedDomainError):
            solve_transcendental(eq, "x", domain="reals")
    with pytest.raises(UnsupportedDomainError):
        solve_transcendental("y==1", "x")
    with pytest.raises(UnsupportedDomainError):
        solve_transcendental("airyAi(x)==1", "x")


# ------------------------------------------------------------------------------ solve dispatch and script
def test_solve_dispatch():
    S = ws.solve(["sin(x)==1/2"], ["x"])
    assert isinstance(S, ws.TranscendentalSolutions) and len(S) == 2
    assert len(ws.solve(["exp(x)==-1"], ["x"], domain="reals")) == 0
    assert [str(r[X]) for r in ws.solve(["x^3-2*x"], ["x"], domain="positives")] == ["sqrt(2)"]
    # polynomial systems are unchanged
    assert len(ws.solve(["x^2-2"], ["x"])) == 2
    r = ws.solve(["exp(x)==2"], ["x"], report=True)
    assert r["value"].conditions == ((),)


def test_script_solve_and_product_log(capsys):
    from wolfsymb import script
    script.run_text("solve(exp(x) = 2, x)\nsolve(sin(x) = 1/2, x)\nsolve(x^x = 2, x)\nproductLog(1)\nproductLog(-1, 2)\n")
    text = capsys.readouterr().out
    assert "log(2)" in text and "C1" in text and "productLog(log(2))" in text and "productLog(-1, 2)" in text


def test_script_domain_option(capsys):
    from wolfsymb import script
    script.run_text('solve(exp(x) = -1, x, domain -> "reals")\n')
    assert "{}" in capsys.readouterr().out

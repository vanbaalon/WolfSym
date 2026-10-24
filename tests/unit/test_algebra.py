"""Algebras with relations: quotient rings, noncommutative algebras, weighted series."""

from fractions import Fraction

import pytest

import wolfsymb as ws
from wolfsymb.errors import DivisionByZeroError, UnsupportedDomainError

x, y, z, t, u, g, q = ws.symbols("x y z t u g q")
xp, xm = ws.symbols("xp xm")
I = ws.I


# --------------------------------------------------------------------- quotient rings


def zhukovsky():
    return ws.quotient_ring([xp, xm], ["g*xp^2 - (u + I/2)*xp + g", "g*xm^2 - (u - I/2)*xm + g"], base=[u, g])


def test_zhukovsky_reduction_is_canonical():
    R = zhukovsky()
    assert R.dimension == 4
    assert R.reduce(xp + 1 / xp) == (u + I / 2) / g
    a = (xp - 1 / xp) * (xm + 1 / xm)
    assert R.equal(a, (xp - 1 / xp) * (u - I / 2) / g)
    e = xp * xm + u * xp + 1
    assert R.reduce(e * R.inverse(e)) == 1
    assert R("xp^2") == R.reduce(xp**2)


def test_base_is_checked():
    with pytest.raises(ValueError):
        ws.quotient_ring([x], ["x^2 - a"], base=[u])


def test_groebner_basis_and_dimension():
    R = ws.quotient_ring([x, y], [x**2 + y**2 - 1, x - y])
    assert R.dimension == 2
    assert R.is_zero(2 * y**2 - 1)
    assert R.reduce(x) == y
    S = ws.quotient_ring([x, y, z], [x**2 - y, x**3 - z], order="degrevlex")
    assert S.dimension is None
    assert S.is_zero(y**3 - z**2)
    with pytest.raises(UnsupportedDomainError):
        S.standard_monomials()


def test_minimal_polynomial_and_zero_divisors():
    R = ws.quotient_ring([x, y], [x**2 - 2, y**2 - 3])
    assert R.minimal_polynomial(x + y, t) == t**4 - 10 * t**2 + 1
    Z = ws.quotient_ring([x], [x**2 - 1])
    with pytest.raises(DivisionByZeroError):
        Z.reduce(1 / (x - 1))


def test_branches_and_certified_series():
    R = zhukovsky()
    b = R.branch(xp, u, leading=u / g, order=3)
    assert b.coefficient(-1) == 1 / g and b.coefficient(1) == -g
    small = R.branch(xp, u, leading=g / u, order=3)
    assert small.coefficient(1) == g
    s = R.series(xp * xm, u, order=0, branches={xp: u / g, xm: u / g})
    assert s.coefficient(-2) == 1 / g**2
    # A cancellation: xp - xm = i/g + O(1/u^2) on the large branches.
    d = R.series(xp - xm, u, order=3, branches={xp: u / g, xm: u / g})
    assert d.coefficient(0) == I / g and d.coefficient(1) == 0


# --------------------------------------------------------------------- noncommutative algebras


def test_weyl_normal_ordering():
    W = ws.weyl_algebra()
    ad, a = W.gens
    assert a * ad == ad * a + 1
    assert (a + ad) ** 2 == ad**2 + 2 * ad * a + a**2 + 1
    assert W("a**ad") == W("ad*a + 1")
    assert repr(a**2 * ad) == "ad**a^2 + 2*a"
    M = ws.weyl_algebra(modes=True, hbar=ws.symbol("hbar"))
    assert M.a(1) * M.ad(1) - M.ad(1) * M.a(1) == ws.symbol("hbar")
    assert M.a(1) * M.ad(2) == M.ad(2) * M.a(1)


def test_virasoro_and_confluence():
    V = ws.virasoro_algebra()
    L = V.L
    assert ws.commutator(L(2), L(-2)) == 4 * L(0) + ws.symbol("c") / 2
    r = V.check_confluence(max_degree=3, label_range=3)
    assert r["confluent"] and r["checked"] == 35 and r["failures"] == []


def test_lie_clifford_grassmann_q():
    su2 = ws.lie_algebra(["e", "f", "h"], {("e", "f"): "h", ("h", "e"): "2*e", ("h", "f"): "-2*f"})
    e, f, h = su2.gens
    C = e * f + f * e + h**2 / 2
    assert all(ws.commutator(C, X).is_zero() for X in (e, f, h))
    Cl = ws.clifford_algebra([[1, 0], [0, -1]])
    g0, g1 = Cl.gens
    assert g0 * g0 == 1 and g1 * g1 == -1 and ws.anticommutator(g0, g1) == 0
    G = ws.grassmann_algebra("t1 t2 t3")
    t1, t2, t3 = G.gens
    assert (t1 + t2 + t3) ** 2 == 0 and t3 * t1 == -t1 * t3
    Q = ws.q_commuting_algebra("x y")
    X, Y = Q.gens
    assert X * Y == q * Y * X
    O = ws.q_oscillator()
    ad, a = O.gens
    assert a * ad == q * ad * a + 1


def test_shift_and_differential_operators():
    S = ws.shift_algebra("u")
    assert S.S * u == (u + I) * S.S
    assert S.S * u * S.Si == u + I
    assert S.Si * (1 / u) * S.S == 1 / (u - I)
    D = ws.differential_algebra("x")
    assert D.D * x**2 == x**2 * D.D + 2 * x
    assert D("D^2*x") == D("x*D^2 + 2*D")


def test_relations_and_completion():
    A = ws.algebra(["x", "y"], ["x*x = y"])
    report = A.check_confluence()
    assert not report["confluent"] and len(report["failures"]) == 1
    B = ws.algebra(["x", "y"], ["x*x = y"], complete=True)
    assert B.completion["confluent"] and len(B.completion["added"]) == 1
    X, Y = B.gens
    assert Y * X == X * Y and X**3 == X * Y


def test_elements_and_expressions():
    W = ws.weyl_algebra()
    ad, a = W.gens
    e = a * ad * a
    expr = e.to_expr()
    assert W(expr) == e
    assert e.terms()[0][0] == [ws.symbol("ad"), ws.symbol("a"), ws.symbol("a")]
    assert W(3) == 3 * W.one()
    with pytest.raises(UnsupportedDomainError):
        W(ws.symbol("a") * ws.symbol("ad"))
    with pytest.raises(TypeError):
        a ^ 2
    assert e.to_text("mathematica") == "ad**a^2 + a"
    P = ws.algebra(["x"], characteristic=5)
    assert (5 * P.x).is_zero() and 6 * P.x == P.x


def test_mathematica_dialect_relations():
    A = ws.algebra(["ad", "a"], ["a ** ad - ad ** a == 1"], dialect="mathematica")
    ad, a = A.gens
    assert a * ad == ad * a + 1
    F = ws.algebra(["L(m)"], ["L[m] ** L[n] == L[n] ** L[m] + (m - n) L[m + n]"], dialect="mathematica")
    assert ws.commutator(F.L(1), F.L(-1)) == 2 * F.L(0)


# --------------------------------------------------------------------- weighted series


def test_weighted_series():
    s = ws.series_weighted(1 / (u - g**2), {g: Fraction(1, 2), u: 1}, 3, points={u: ws.oo})
    assert [w for w, _ in s.parts] == [1, 3]
    assert s.part(1) == 1 / u
    assert ws.expand(s.part(3) - g**2 / u**2) == 0
    e = ws.series_weighted(ws.exp(x + y), {x: 1, y: 2}, 2)
    assert ws.expand(e.truncate() - (1 + x + y + x**2 / 2)) == 0


def test_external_groebner_backends():
    from wolfsymb import external
    x, y, z, t = ws.symbols("x y z t")
    c4 = [x + y + z + t, x * y + y * z + z * t + t * x, x * y * z + y * z * t + z * t * x + t * x * y, x * y * z * t - 1]
    ref = ws.quotient_ring([x, y, z, t], c4, order="degrevlex", backend="buchberger")
    for backend in ("msolve", "singular"):
        if not external.available("msolve" if backend == "msolve" else "Singular"):
            continue
        R = ws.quotient_ring([x, y, z, t], c4, order="degrevlex", backend=backend)
        assert R.backend == backend
        assert sorted(map(str, R.basis)) == sorted(map(str, ref.basis))
    if external.available("Singular"):
        u, g = ws.symbols("u g")
        rels = [g * x**2 - (u + 1) * x + g, g * y**2 - (u - 1) * y + g]
        assert ws.quotient_ring([x, y], rels, backend="singular").basis == ws.quotient_ring([x, y], rels).basis
    with pytest.raises(ValueError):
        ws.quotient_ring([x], [x**2 + ws.I], backend="msolve")


def test_newton_puiseux_branches():
    x, u = ws.symbols("x u")
    R = ws.quotient_ring([x], [x**3 - u * x - 1])
    up = R.branch(x, u, leading=ws.sqrt(u), order=3)
    dn = R.branch(x, u, leading=-1 / u, order=4)
    for b in (up, dn):  # each branch satisfies the relation to the computed order
        val = ws.series(ws.substitute(x**3 - u * x - 1, {x: b.truncate()}), u, ws.oo, 1)
        assert all(c == 0 for _, c in val.terms())
    # A double root at leading order that splits: more leading terms choose the branch.
    R2 = ws.quotient_ring([x], [ws.expand((x - u) ** 2 - u - 1)])
    with pytest.raises(UnsupportedDomainError):
        R2.branch(x, u, leading=u, order=1)
    b = R2.branch(x, u, leading=u + ws.sqrt(u), order=1)
    assert b.coefficient(ws.rational(1, 2)) == ws.rational(1, 2)
    R3 = ws.quotient_ring([x], [ws.expand((x - u) ** 3) - 1 / u])
    b3 = R3.branch(x, u, leading=u + u ** ws.rational(-1, 3), order=2)
    assert b3.coefficient(-1) == 1


def test_ore_consistency_and_quotient_coefficients():
    u, g, xp = ws.symbols("u g xp")
    good = ws.algebra(["S", "D"], ["D*S = S*D"], ore={"S": ("u", I), "D": ("u", "derivation")})
    assert good.check_confluence()["confluent"]
    bad = ws.algebra(["S", "D"], ["D*S = 2*S*D"], ore={"S": ("u", I), "D": ("u", "derivation")})
    assert not bad.check_confluence()["confluent"]
    with pytest.raises(UnsupportedDomainError):
        ws.algebra(["D"], ore={"D": ("u", "derivation")})._alg.set_ore("D", u, I, True)
    R = ws.quotient_ring([xp], [g * xp**2 - (u + I / 2) * xp + g])
    C = ws.algebra(["S"], ore={"S": (u, I)}, coefficients=R)
    assert C(xp + 1 / xp) == C((u + I / 2) / g)
    assert C.S * u == (u + I) * C.S
    # xp is an algebraic function of u: the shift cannot treat it as a constant, and its image
    # is outside the ring; generator-free reductions shift normally.
    assert C.S * (xp + 1 / xp) == C((u + 3 * I / 2) / g) * C.S
    for coefficient in (xp, xp**2 + u):
        with pytest.raises(UnsupportedDomainError, match="xp"):
            C.S * coefficient
    assert str(xp * C.S) == "xp*S"
    c = ws.symbol("c")
    K = ws.algebra(["S"], ore={"S": (u, 1)}, coefficients=ws.quotient_ring([c], [c**2 - 2]))
    assert K.S * (c * u) == (c * u + c) * K.S


def test_nc_printing_signs_and_quotients():
    S = ws.shift_algebra()
    assert str((S.S - 1) * ws.symbol("u")) == "(u + I)*S - u"
    X, Y = ws.q_commuting_algebra("x y").gens
    assert str(Y * X) == "(1 / q)*x**y"


def test_confluence_proofs_for_all_labels():
    # Lie-type templates: graded antisymmetry and the graded Jacobi identity with symbolic labels.
    for A in (ws.virasoro_algebra(), ws.weyl_algebra(modes=True),
              ws.algebra(["psi(i)"], ["anticomm(psi(i), psi(j)) = delta(i - j)"]),
              ws.algebra(["J(m)"], ["comm(J(m), J(n)) = k*m*delta(m + n)"])):
        r = A.check_confluence()
        assert r["proved"] and r["proof"] == "graded Jacobi identity"
    assert ws.q_commuting_algebra("x y").prove_confluence()["method"] == "skew relations"
    assert ws.q_oscillator().check_confluence()["proof"].startswith("all critical overlaps")
    # A wrong central term breaks antisymmetry, a wrong bracket breaks Jacobi: never proved.
    bad = ws.algebra(["L(m)"], ["comm(L(m), L(n)) = (m - n)*L(m + n) + c*m^2*delta(m + n)"])
    assert not bad.prove_confluence()["proved"] and not bad.check_confluence()["confluent"]
    bad = ws.algebra(["L(m)"], ["comm(L(m), L(n)) = (m - n)*L(m + n) + (m - n)*L(2*m + 2*n)"])
    assert "Jacobi" in bad.prove_confluence()["reason"]

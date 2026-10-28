"""Galois groups of irreducible polynomials over Q, degree <= 7 (core plan C1b). The expected groups are classical
(Dummit 1991 for quintics, the LMFDB numbering of transitive groups); every result is also cross-checked against
the Frobenius cycle types seen modulo primes."""
import pytest

from wolfsymb import parse
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.galois import frobenius_cycle_types, galois_group, transitive_group, _types
from wolfsymb.toradicals import is_solvable_quintic

CASES = [
    ("x^3 - 3*x + 1", (3, 1), "C3"),
    ("x^3 - 2", (3, 2), "S3"),
    ("x^4 + 1", (4, 2), "V4"),
    ("x^4 - 2", (4, 3), "D4"),
    ("x^5 - 5*x + 12", (5, 2), "D5"),
    ("x^5 + 20*x + 32", (5, 2), "D5"),
    ("x^5 - 2", (5, 3), "F20"),
    ("x^5 + 15*x + 12", (5, 3), "F20"),
    ("x^5 - x - 1", (5, 5), "S5"),
    ("x^5 + x^4 - 4*x^3 - 3*x^2 + 3*x + 1", (5, 1), "C5"),          # 2 cos(2 pi/11)
    ("x^6 + x^5 + x^4 + x^3 + x^2 + x + 1", (6, 1), "C6"),
    ("x^6 - 2", (6, 3), None),
    ("x^6 + 3*x^3 + 3", (6, 5), None),
    ("x^7 - 7*x + 3", (7, 5), "PSL(3,2)"),
    ("x^7 - 2", (7, 4), "F42"),
    ("x^7 + x + 1", (7, 7), "S7"),
]


@pytest.mark.parametrize("p,nk,name", CASES)
def test_known_groups(p, nk, name):
    g = galois_group(parse(p))
    assert (g.degree, g.index) == nk
    if name:
        assert g.name == name
    assert g.order == len(set(__import__("wolfsymb.galois", fromlist=["_elems"])._elems(*nk)))
    assert frobenius_cycle_types(_coeffs(p)) <= _types(*nk)


def _coeffs(p):
    from wolfsymb.galois import _poly_int
    return _poly_int(parse(p))


@pytest.mark.parametrize("p,abelian", [("x^3 - 3*x + 1", True), ("x^3 - 2", False), ("x^4 + 1", True),
                                       ("x^4 - 2", False), ("x^6 + x^5 + x^4 + x^3 + x^2 + x + 1", True),
                                       ("x^5 - 5*x + 12", False)])
def test_is_abelian(p, abelian):
    assert galois_group(parse(p)).is_abelian() is abelian


@pytest.mark.parametrize("p", ["x^5 - 5*x + 12", "x^5 - 2", "x^5 - x - 1", "x^5 + 15*x + 12", "x^5 - x + 1"])
def test_solvable_agrees_with_dummit_resolvent(p):
    from wolfsymb.toradicals import _dummit_solvable
    g = galois_group(parse(p)).solvable
    assert is_solvable_quintic(_coeffs(p)) is g
    assert _dummit_solvable(_coeffs(p)) in (g, None)


def test_errors():
    with pytest.raises(UnsupportedDomainError):
        galois_group(parse("x^4 - 1"))
    with pytest.raises(UnsupportedDomainError):
        galois_group(parse("x^8 + x + 1"))          # (x^2 + x + 1) (...)
    with pytest.raises(UnsupportedDomainError):
        galois_group(parse("x^12 + x + 1"))
    assert transitive_group(5, 3).order == 20


def test_script(capsys):
    from wolfsymb.script import run_text
    run_text("galoisGroup(x^5 - 2)\ntransitiveGroup(4, 3)")
    assert "TransitiveGroup(5, 3)" in capsys.readouterr().out


# ------------------------------------------------------------------------------------------------ degree 8 to 11
# LMFDB number fields with their stated Galois groups (the full list: tests/differential/galois/cases.py)

BIG = [
    ([1, -6, -20, -22, -11, -2, 0, 0, 1], (8, 44)),                     # beta + sqrt(beta), beta^4 = beta + 1
    ([-2, 0, 0, 0, 0, 0, 0, 0, 1], (8, 8)),                             # x^8 - 2
    ([576, 0, -960, 0, 352, 0, -40, 0, 1], (8, 3)),                     # sqrt(2) + sqrt(3) + sqrt(5)
    ([1] * 11, (10, 1)),                                                 # cyclotomic, p = 11
    ([-2] + [0] * 9 + [1], (10, 5)),                                     # x^10 - 2: F(5) x C2
    ([-1, -1] + [0] * 8 + [1], (10, 45)),                                # x^10 - x - 1: S10
]


def _lmfdb_rows(degrees, per_group=1):
    import importlib.util
    import os
    path = os.path.join(os.path.dirname(__file__), "..", "differential", "galois", "cases.py")
    spec = importlib.util.spec_from_file_location("galois_lmfdb_cases", path)    # not `cases`: other corpora use it
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    CASES = mod.CASES
    seen = {}
    out = []
    for lab, cs, want in CASES:
        if len(cs) - 1 in degrees and seen.get(want, 0) < per_group:
            seen[want] = seen.get(want, 0) + 1
            out.append((lab, cs, want))
    return out


@pytest.mark.parametrize("lab,cs,want", _lmfdb_rows((8, 9, 10, 11)))
def test_lmfdb_degree_8_to_11(lab, cs, want):
    import time
    t = time.perf_counter()
    g = galois_group(list(cs))
    assert f"{g.degree}T{g.index}" == want
    assert frobenius_cycle_types(list(cs)) <= _types(g.degree, g.index)
    assert time.perf_counter() - t < 2.0


@pytest.mark.parametrize("cs,nk", BIG)
def test_known_degree_8(cs, nk):
    g = galois_group(cs)
    assert (g.degree, g.index) == nk


def _labelled_invariant_is_integral(cs, g):
    import mpmath
    import random
    from wolfsymb.algebraic import AlgNum
    from wolfsymb.galois import _closure
    G = _closure([tuple(i - 1 for i in p) for p in g.generators()])
    assert len(G) == g.order
    rng = random.Random(3)
    M = [rng.randrange(0, 3) for _ in range(len(cs) - 1)]
    with mpmath.workdps(50):
        ys = []
        for r in AlgNum.all_roots([str(c) for c in cs]):
            en = r.enclosure(200)
            ys.append(mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])) * cs[-1])
        v = mpmath.fsum(mpmath.fprod(ys[p[i]] ** e for i, e in enumerate(M) if e) for p in G)
        return abs(v.imag) < 1e-25 and abs(v.real - mpmath.nint(v.real)) < 1e-25


@pytest.mark.parametrize("cs", [[-2, 0, 0, 0, 0, 0, 0, 0, 1], [576, 0, -960, 0, 352, 0, -40, 0, 1],
                                [1, -5, -1, 4, 2, 3, -7, -3, 0, 1], [3, 0, 0, 3, 0, 0, 1], [-2, 0, 0, 0, 0, 1]])
def test_root_labelling(cs):
    """generators() act on the roots in Root order: the labelled group's invariants are integers at the roots."""
    g = galois_group(cs)
    assert _labelled_invariant_is_integral(cs, g)


def test_degree_11_solvable_and_mathieu():
    assert galois_group(parse("x^11 - 2")).name.startswith("F_110")
    assert galois_group(parse("x^11 - x - 1")).index == 8
    g = galois_group([90, 2805, -10950, -5075, -1400, 796, 232, 70, -50, -5, -2, 1])   # LMFDB 11.3.6561e18.1
    assert (g.index, g.order, g.solvable) == (6, 7920, False)


def test_tables_degree_8_to_11():
    from wolfsymb.galois import _closure, _tg
    counts = {8: 50, 9: 34, 10: 45, 11: 8}
    for n, N in counts.items():
        try:
            tg = _tg(n)
        except UnsupportedDomainError:
            continue
        assert tg["N"] == N
        for k in range(1, N - 1):
            if tg["orders"][k - 1] <= 1500:
                assert len(_closure(tg["gens"][k - 1])) == tg["orders"][k - 1]
        assert transitive_group(n, N).order == tg["orders"][-1]

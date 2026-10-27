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
        galois_group(parse("x^8 + x + 1"))
    assert transitive_group(5, 3).order == 20


def test_script(capsys):
    from wolfsymb.script import run_text
    run_text("galoisGroup(x^5 - 2)\ntransitiveGroup(4, 3)")
    assert "TransitiveGroup(5, 3)" in capsys.readouterr().out

"""Single-valued and motivic MZVs (wolfsymb.mzv_motivic; C++ cpp/mzv/svmzv.hpp)."""

import pytest

from wolfsymb import api, symbol
from wolfsymb.api import zeta
from wolfsymb.mzv_motivic import (from_f_alphabet, is_single_valued, to_zeta_sv, zeta_coaction, zeta_derivative,
                                  zeta_f_alphabet, zeta_sv, zeta_sv_expand, zeta_sv_generators, zeta_sv_numeric)


def same(a, b):
    return api.expand(api.zeta_reduce(a) - api.zeta_reduce(b)) == 0


def test_brown_values():
    # Brown (arXiv:1309.5309) writes the smallest index first: his zeta_sv(3,5) is zeta_sv(5, 3) here
    assert same(zeta_sv_expand(zeta_sv(5, 3)), -10 * zeta(3) * zeta(5))
    assert same(zeta_sv_expand(zeta_sv(3, 5, 3)), 2 * zeta(3, 5, 3) - 2 * zeta(3) * zeta(5, 3) - 10 * zeta(3)**2 * zeta(5))
    assert zeta_sv_expand(zeta_sv(4)) == 0


def test_round_trip_and_refusal():
    x = symbol("x")
    e = zeta_sv(3) * zeta_sv(5) + x * zeta_sv(3, 3, 5)
    assert same(zeta_sv_expand(to_zeta_sv(zeta_sv_expand(e))), zeta_sv_expand(e))
    assert is_single_valued(zeta(3)**2) and not is_single_valued(zeta(5, 3))
    with pytest.raises(Exception) as ex:
        to_zeta_sv(zeta(5, 3))
    assert getattr(ex.value, "code", "") == "E_NOT_SINGLE_VALUED"
    assert zeta_sv_generators(11) == [(3,), (5,), (7,), (9,), (11,), (5, 3, 3)]


def test_numeric_value():
    v = zeta_sv_numeric(zeta_sv(5, 3), 30)
    w = api.evaluate(-10 * zeta(3) * zeta(5), backend="arb", digits=30)
    assert abs(float(v.real) - float(w.real)) < 1e-12


def test_derivations_coaction_f_alphabet():
    assert same(zeta_derivative(zeta(5, 3), 5), -5 * zeta(3))
    assert same(zeta_derivative(zeta(3) * zeta(5), 3), zeta(5))
    pairs = zeta_coaction(zeta(3) * zeta(5), 5)
    assert len(pairs) == 1 and same(pairs[0][1], zeta(3))
    f = zeta_f_alphabet(zeta(3, 5, 3))
    assert same(from_f_alphabet(f), zeta(3, 5, 3))
    assert api.to_mathematica(zeta_f_alphabet(zeta(5, 3))) == "-5*fWord[5, 3]"

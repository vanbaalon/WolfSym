"""Symbol calculus (wolfsymb.symbol_calculus; C++ cpp/symbols)."""

from wolfsymb import api, symbols
from wolfsymb.symbol_calculus import (SB, alphabet, integrability_failures, integrable_basis, integrable_dimensions,
                                      is_integrable, lift_symbol, coaction, CT,
                                      symbol_derivative, symbol_of, symbol_shuffle)

x, y, z = symbols("x y z")


def same(a, b):
    return api.together(api.expand(a - b)) == 0


def test_symbols_of_polylogs():
    assert same(symbol_of(api.polyLog(2, 1 - x)), -SB(x, 1 - x))
    assert same(symbol_of(api.log(x) * api.log(1 - x)), SB(x, 1 - x) + SB(1 - x, x))
    assert same(symbol_of(api.mpl(z, 0, 1)), SB(1 - z, z))
    assert symbol_of(api.zeta(3) * api.log(x)) == 0
    assert set(map(str, alphabet(symbol_of(api.polyLog(3, x * y))))) == {"x", "y", "-x * y + 1"} or len(alphabet(symbol_of(api.polyLog(3, x * y)))) == 3


def test_integrability_and_dimensions():
    assert integrability_failures(SB(x, y)) == [0]
    assert is_integrable(SB(x, y) + SB(y, x))
    assert same(symbol_derivative(-SB(x, 1 - x), x), SB(x) / (1 - x))
    assert same(symbol_shuffle(SB(x), SB(y)), SB(x, y) + SB(y, x))
    assert integrable_dimensions([x, 1 - x, y, 1 - y, x + y, 1 - x - y], 3) == [6, 27, 109]


def test_constrained_spaces_and_bases():
    assert integrable_dimensions([x, 1 - x], 3, last_entries=[x]) == [1, 2, 4]
    # no x ⊗ y / y ⊗ x anywhere: only pure powers survive
    assert integrable_dimensions([x, y], 3, adjacency=[(x, y), (y, x)]) == [2, 2, 2]
    assert integrable_dimensions([x, y], 3, steinmann=[(x, y), (y, x)]) == [2, 2, 2]  # x⊗y needs y⊗x (integrability)
    assert integrable_dimensions([x, 1 - x], 3, steinmann=[(x, 1 - x)]) == [2, 3, 6]
    B = integrable_basis([x, y, 1 - x - y], 2)
    assert len(B) == integrable_dimensions([x, y, 1 - x - y], 2)[1]
    assert all(is_integrable(b) for b in B)
    assert integrable_basis([x, 1 - x], 2, last_entries=[x]) == [SB(x, x), SB(1 - x, x)]


def test_lift_symbol():
    from wolfsymb import polyLog, log
    s = symbol_of(polyLog(2, x / (1 - y)) * log(y) + polyLog(3, 1 - x - y))
    assert symbol_of(lift_symbol(s, [x, y])) == s
    assert str(lift_symbol(symbol_of(polyLog(2, x * y)), [x, y])) == "-mpl(x, 0, 1 / y)"


def test_coaction():
    from wolfsymb import polyLog, log
    assert coaction(polyLog(2, x), 1) == -CT(log(1 - x), log(x))
    assert str(coaction(polyLog(3, x), 0)) == "CT(hpl(x, 0, 0, 1), 1)"

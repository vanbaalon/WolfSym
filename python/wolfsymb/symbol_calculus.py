"""Symbol calculus for multiple polylogarithms and spaces of integrable symbols (C++: cpp/symbols).

Conventions (Duhr, arXiv:1411.7538): the first entry carries the branch cuts, the last entry the derivative;
entries are multiplicative and factored into irreducible letters; torsion and (by default) rational constants are
dropped; the symbol of an MZV or of pi is 0. A symbol is written sum c SB(l1, ..., ln).

>>> from wolfsymb import polyLog, log, symbols
>>> from wolfsymb.symbol_calculus import *
>>> x, y = symbols("x y")
>>> symbol_of(polyLog(2, 1 - x))               # -SB(x, 1 - x)
>>> integrability_failures(SB(x, y))            # [0]
>>> integrable_dimensions([x, 1 - x, y, 1 - y, x + y, 1 - x - y], 4)   # [6, 27, 109, 417]
"""

from __future__ import annotations

from . import _core
from .api import _as_expr

__all__ = ["SB", "symbol_of", "alphabet", "integrability_failures", "is_integrable", "symbol_derivative",
           "last_entries", "symbol_shuffle", "integrable_dimensions"]


def SB(*letters):
    """The symbol tensor SB(l1, ..., ln) as an expression."""
    args = [_as_expr(a) for a in letters]
    ctx = args[0].context if args else _core.default_context()
    return _core.function("SB", len(args), ctx)(*args)


def symbol_of(e, keep_constants: bool = False):
    """The symbol of e (log, polyLog, mpl = Goncharov G, hpl, products and sums): sum c SB(l1, ..., ln).
    keep_constants=True keeps rational constants as prime letters (as PolyLogTools does)."""
    return _core.symbol_of(_as_expr(e), bool(keep_constants))


def alphabet(sym) -> list:
    """The letters of a symbol (irreducible polynomials, sign-normalised)."""
    return list(_core.symbol_alphabet(_as_expr(sym)))


def integrability_failures(sym) -> list:
    """The positions p (0-based) where the integrability condition on entries p, p+1 fails."""
    return list(_core.symbol_integrability_failures(_as_expr(sym)))


def is_integrable(sym) -> bool:
    return not integrability_failures(sym)


def symbol_derivative(sym, x):
    """The symbol of dF/dx: the last entry is differentiated, sum c (d log l_n / dx) SB(l1, ..., l_(n-1))."""
    return _core.symbol_derivative(_as_expr(sym), _as_expr(x))


def last_entries(sym) -> list:
    """The {n-1, 1} coproduct: [(last letter, symbol of weight n - 1)]."""
    return list(_core.symbol_last_entries(_as_expr(sym)))


def symbol_shuffle(a, b):
    """The shuffle product: the symbol of a product of functions."""
    return _core.symbol_shuffle(_as_expr(a), _as_expr(b))


def integrable_dimensions(letters, max_weight: int, first_entries=None) -> list:
    """Dimensions of the spaces of integrable symbols of weight 1..max_weight over the letters (rational functions,
    multiplicatively independent), with the first entries restricted to `first_entries` (all letters by default).
    The integrability tensor is sampled modulo 62-bit primes (as SymBuild); two primes must agree."""
    return list(_core.symbol_integrable_dimensions([_as_expr(l) for l in letters], int(max_weight),
                                                   [_as_expr(l) for l in (first_entries or [])]))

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
           "last_entries", "symbol_shuffle", "integrable_dimensions", "integrable_basis",
           "lift_symbol", "coaction", "CT", "product_projector", "antipode", "cobracket", "nonclassical_components",
           "is_classical", "coproduct_component"]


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


def _constraint_args(letters, first_entries, last_entries, steinmann, adjacency):
    E = lambda xs: [_as_expr(l) for l in (xs or [])]
    P = lambda ps: [(_as_expr(a), _as_expr(b)) for a, b in (ps or [])]
    return [_as_expr(l) for l in letters], E(first_entries), E(last_entries), P(steinmann), P(adjacency)


def integrable_dimensions(letters, max_weight: int, first_entries=None, *, last_entries=None, steinmann=None,
                          adjacency=None) -> list:
    """Dimensions of the spaces of integrable symbols of weight 1..max_weight over the letters (rational functions,
    multiplicatively independent).

    first_entries: allowed first entries (all letters by default); last_entries: allowed final entries (applied at
    each weight); steinmann: pairs (a, b) never the first two entries a ⊗ b; adjacency: pairs (a, b) never adjacent
    as ... ⊗ a ⊗ b ⊗ ... anywhere (extended Steinmann, cluster adjacency). The integrability tensor is sampled
    modulo 62-bit primes (as SymBuild); two primes must agree."""
    L, F, La, St, Ad = _constraint_args(letters, first_entries, last_entries, steinmann, adjacency)
    if not (La or St or Ad):
        return list(_core.symbol_integrable_dimensions(L, int(max_weight), F))
    return list(_core.symbol_constrained_dimensions(L, int(max_weight), F, La, St, Ad))


def integrable_basis(letters, weight: int, first_entries=None, *, last_entries=None, steinmann=None,
                     adjacency=None, max_terms: int = 2000000) -> list:
    """An exact basis of the integrable symbols of the given weight (same constraints as integrable_dimensions), as
    sums c SB(...) with rational c: the canonical row-reduced basis, built modulo primes weight by weight and lifted
    to Q by Chinese remaindering and rational reconstruction."""
    L, F, La, St, Ad = _constraint_args(letters, first_entries, last_entries, steinmann, adjacency)
    return list(_core.symbol_integrable_basis(L, int(weight), F, La, St, Ad, int(max_terms)))


def lift_symbol(sym, variables) -> object:
    """A function whose symbol is `sym` (modulo functions with vanishing symbol: MZVs, π, rational constants), as a
    polynomial in mpl(x, a1, ..., an) = G(a1, ..., an; x) in the fibration basis of the variable order: G's in the
    first variable with arguments depending on the later ones, then G's in the second, and so on (as PolyLogTools'
    FiberSymbol). The alphabet must be linearly reducible in that order."""
    vs = [variables] if not isinstance(variables, (list, tuple)) else variables
    return _core.symbol_lift(_as_expr(sym), [_as_expr(v) for v in vs])


def CT(left, right):
    """The coaction tensor CT(F1, F2) = F1 ⊗ F2 (bilinear, as returned by coaction)."""
    return _core.function("CT", 2, _as_expr(left).context)(_as_expr(left), _as_expr(right))


def coaction(f, right_weight=None):
    """Goncharov's coaction Δ(f) = Σ c CT(f1, f2) on multiple polylogarithms: f1 is the full function, f2 is taken
    modulo iπ (π and even zetas there vanish). right_weight=k keeps the component Δ_(n−k, k) (k = 1: last entries
    as functions; k = 0: f ⊗ 1). Inputs: log, polyLog, mpl, hpl, zeta(n), π, products and sums."""
    return _core.mpl_coaction(_as_expr(f), -1 if right_weight is None else int(right_weight))


def product_projector(sym):
    """The product projector Pi = rho/n on a symbol of weight n (it kills shuffle products):
    rho(a1..an) = rho(a1..a(n-1)) ⊗ an - rho(a2..an) ⊗ a1 (PolyLogTools eqs. (47)-(49))."""
    return _core.symbol_product_projector(_as_expr(sym))


def antipode(sym):
    """The antipode on symbols: SB(a1, ..., an) -> (-1)^n SB(an, ..., a1)."""
    return _core.symbol_antipode(_as_expr(sym))


def cobracket(sym, p: int):
    """The cobracket component delta_{p, n-p} (p <= n - p) of a weight-n symbol as sum c CT(SB(...), SB(...)):
    Pi(a1..ap) ⊗ Pi(a(p+1)..an) - Pi(a(q+1)..an) ⊗ Pi(a1..aq), q = n - p."""
    return _core.symbol_cobracket(_as_expr(sym), int(p))


def nonclassical_components(sym) -> list:
    """The p in 2..n/2 with delta_{p,n-p}(sym) != 0."""
    return list(_core.symbol_nonclassical_components(_as_expr(sym)))


def is_classical(f) -> bool:
    """Whether the weight-n function (or symbol) f passes the test for classical polylogarithms: delta_{p,n-p}
    of its symbol vanishes for 2 <= p <= n - 2 (Goncharov; a theorem at weight 4, conjectured beyond; then f is a
    combination of Li_n and products of lower weight, modulo constants)."""
    s = _as_expr(f)
    if "SB(" not in str(s):
        s = symbol_of(s)
    return not _core.symbol_nonclassical_components(s)


def coproduct_component(f, parts):
    """The coproduct component Delta_{n1, ..., nk}(f) as sum c CT(f1, ..., fk) with fi of weight ni
    ((Delta_{n1..n(k-1)} ⊗ id) Delta_{n - nk, nk}, PolyLogTools eq. (24))."""
    return _core.coproduct_component(_as_expr(f), [int(p) for p in parts])

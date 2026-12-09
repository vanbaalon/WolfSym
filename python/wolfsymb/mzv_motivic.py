"""Single-valued and motivic multiple zeta values (C++: cpp/mzv/svmzv.hpp).

Words follow the WolfSymb order: zeta(s1, ..., sk) = sum_{n1 > ... > nk >= 1} prod n_j^-s_j (s1 on the largest
index); Brown's papers write the reverse (his zeta_sv(3,5) is zeta_sv(5, 3) here).

>>> zeta_sv(5, 3)                        # the expression zetaSV(5, 3)
>>> zeta_sv_expand(zeta_sv(5, 3))        # -10*zeta(3)*zeta(5)
>>> to_zeta_sv(4 * zeta(3)**2)           # zetaSV(3)^2
>>> zeta_sv_numeric(zeta_sv(3, 5, 3), 30)
>>> zeta_derivative(zeta(5, 3), 5)       # -5*zeta(3)   (Brown's derivation d_5)
>>> zeta_coaction(zeta(3) * zeta(5), 3)  # [(zeta(3), zeta(5))]
>>> zeta_f_alphabet(zeta(5, 3))          # f-alphabet image, -5*fWord(5, 3) + ...
"""

from __future__ import annotations

from . import _core
from .api import _as_expr

__all__ = ["zeta_sv", "zeta_sv_expand", "to_zeta_sv", "zeta_sv_numeric", "is_single_valued", "zeta_sv_generators",
           "zeta_derivative", "zeta_coaction", "zeta_f_alphabet", "from_f_alphabet"]


def zeta_sv(*s):
    """The single-valued multiple zeta value zetaSV(s1, ..., sk) = sv(zeta(s1, ..., sk)) as an expression."""
    if not s:
        raise TypeError("zeta_sv needs at least one index")
    return _core.zeta_sv_call(_core.default_context(), [int(a) for a in s])


def zeta_sv_expand(e, even_basis: str = "pi"):
    """Every zetaSV(...) in e written in ordinary MZVs (Data Mine basis), expanded. sv is a ring homomorphism
    with sv(zeta(2)) = 0 and sv(zeta(2n+1)) = 2 zeta(2n+1) (Brown's single-valued map)."""
    return _core.zeta_sv_expand(_as_expr(e), even_basis)


def to_zeta_sv(e):
    """e (a polynomial in MZVs; weight-0 symbols allowed as coefficients) written in the single-valued basis:
    products of zetaSV(g), g the odd-weight Data Mine generators. Raises E_NOT_SINGLE_VALUED otherwise."""
    return _core.to_zeta_sv(_as_expr(e))


def zeta_sv_numeric(e, digits: int = 30):
    """Numerical value of e with zetaSV(...) (and MZVs), certified with Arb."""
    from .api import evaluate
    return evaluate(zeta_sv_expand(e), backend="arb", digits=int(digits))


def is_single_valued(e) -> bool:
    """Whether e lies in the algebra of single-valued MZVs."""
    return _core.is_single_valued(_as_expr(e))


def zeta_sv_generators(weight: int) -> list:
    """The odd-weight Data Mine generators up to `weight`: zetaSV of them, and products, span the single-valued MZVs."""
    return [tuple(w) for w in _core.zeta_sv_generators(int(weight))]


def zeta_derivative(e, r: int):
    """Brown's derivation d_r (r odd >= 3), "the derivative with respect to zeta(r)": the zeta(r) component of
    the infinitesimal coaction D_r, an MZV expression of weight (weight - r). Canonical for r <= 9; from r = 11
    on it depends on the basis of the Lie coalgebra (here the Data Mine generators)."""
    return _core.zeta_derivative(_as_expr(e), int(r))


def zeta_coaction(e, r: int) -> list:
    """The infinitesimal coaction D_r(e), r odd >= 3, as [(h, X_h)]: D_r(e) = sum h (x) X_h over the weight-r
    Data Mine generators h (the left factor modulo products and zeta(2))."""
    return list(_core.zeta_coaction(_as_expr(e), int(r)))


def zeta_f_alphabet(e):
    """Brown's f-alphabet image of e: sum c f2^k fWord(a1, ..., an), with phi(zeta(2n+1)) = fWord(2n+1),
    phi(zeta(2)) = f2 (fWord is non-commutative; products of words are shuffles)."""
    return _core.zeta_f_alphabet(_as_expr(e))


def from_f_alphabet(f):
    """The inverse of zeta_f_alphabet: an expression in f2 and fWord(...) back to MZVs."""
    return _core.from_f_alphabet(_as_expr(f))

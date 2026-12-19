"""Harmonic polylogarithms: algebra, values at 1, argument transformations, series, and single-valued HPLs
(C++: cpp/polylog/hplalg).

HPLs are the head hpl(x, a1, ..., an) = H(a1, ..., an; x) of Remiddi and Vermaseren (letters -1, 0, 1; a1 outermost,
dH(a w; x)/dx = f_a(x) H(w; x), f_0 = 1/x, f_1 = 1/(1 - x), f_-1 = 1/(1 + x)).

>>> from wolfsymb import parse, symbols
>>> from wolfsymb.hpl_algebra import *
>>> x, z = symbols("x z")
>>> shuffle_expand(parse("hpl(x, 0)*hpl(x, 0, 1)"))     # 2 hpl(x, 0, 0, 1) + hpl(x, 0, 1, 0)
>>> at_one([0, 1, 0])                                   # -2 zeta(3)
>>> transform([1, 0], x, "1-x")                         # hpl(x, 0, 1) - zeta(2)
>>> series([0, 1], x, 3)                                # x + x^2/4 + x^3/9
>>> svhpl([0, 1], z)                                    # hpl(z,0,1) + hpl(conj z,1,0) + log(z) hpl(conj z,1)
>>> sv_transform([0, 0, 1, 1], z, "conj")              # svhpl(z,1,1,0,0) - 2 zeta(3) svhpl(z,1)
>>> sv_reduce(svhpl([0, 1], z) * svhpl([1], z), z)     # svhpl(z,0,1,1) + 2 svhpl(z,1,0,1) + ...

Single-valued HPLs are also first-class heads: svhpl(z, a1, ..., an) is Brown's L_w(z) in the HPL convention
(d/dz svhpl(z, 1, w) = svhpl(z, w)/(1 - z)), svmpl(z, a1, ..., an) = (-1)^#1(w) svhpl(z, w) the same object in the
G convention (d/dz svmpl(z, 1, w) = svmpl(z, w)/(z - 1)). The functions below that take words have
convention="H" | "G"; tables are then read in that basis and results written with that head. zSum(n, b1, ..., bk)
is the nested sum Z_b(n) = sum_{n >= i1 > ... > ik >= 1} i1^-b1 ... ik^-bk.

Single-valued HPLs follow F. Brown (C. R. Acad. Sci. Paris 338 (2004) 527) in the conventions of Dixon, Duhr and
Pennington (arXiv:1207.0186): L(z) = L_X(z) ~L_Y(conj z), with y1 fixed by the Drinfeld associator. They are real
analytic and single-valued on C minus {0, 1}, and satisfy d/dz L(a w; z) = f_a(z) L(w; z).
"""

from __future__ import annotations

from . import _core
from .api import _as_expr
from .errors import UnsupportedDomainError

__all__ = ["shuffle_expand", "at_one", "transform", "series", "svhpl", "sv_expansion", "sv_expand", "sv_coefficients",
           "sv_reduce", "is_single_valued", "sv_shuffle", "sv_transform", "sv_transform_table", "sv_rewrite",
           "sv_at_one", "sv_expansion_at_zero", "sv_series", "sv_diagonal", "sv_dz", "sv_dzbar", "kn_shift",
           "kn_crossing", "kn_symmetrize", "hpl_coefficient", "zsum_generating", "zsum_stuffle", "zeta_reg",
           "nones", "word_orbit", "canonical_word"]


def shuffle_expand(expr):
    """Products of HPLs with the same argument as linear combinations of HPLs (H_u H_v = sum over u ш v), including
    the weight-1 ones the head evaluates to logs (log x, log(1 - x), log(1 + x)) when they multiply an HPL."""
    return _core.hpl_shuffle_expand(_as_expr(expr))


def at_one(word):
    """H(word; 1) in MZVs and alternating Euler sums, shuffle-regularised (H(0; 1) = H(1; 1) = 0)."""
    return _core.hpl_at_one([int(a) for a in word])


def transform(word, x, kind: str):
    """H(word; f(x)) as HPLs of x with MZV constants, for kind "1-x" (letters 0, 1), "-x", or "(1-x)/(1+x)"."""
    return _core.hpl_transform([int(a) for a in word], _as_expr(x), str(kind))


def series(word, x, order: int):
    """The expansion of H(word; x) at x = 0 through x^order, with powers of log(x) (exact rational coefficients)."""
    return _core.hpl_series([int(a) for a in word], _as_expr(x), int(order))


def _w(word):
    return [int(a) for a in word]


def _zb(z, zbar):
    from .api import conjugate
    z = _as_expr(z)
    return z, (_as_expr(zbar) if zbar is not None else conjugate(z))


def svhpl(word, z, convention: str = "H", zbar=None):
    """Brown's single-valued HPL L(word; z) (letters 0, 1) as a sum of hpl(z, u) hpl(zbar, v) with MZV
    coefficients; zbar defaults to conjugate(z). convention "G" gives svmpl(z, word) = (-1)^#1 svhpl(z, word)."""
    z, zb = _zb(z, zbar)
    return _core.sv_expanded(_w(word), z, zb, convention)


def sv_expansion(word):
    """The expansion of svhpl(z, word) as [(u, v, c)]: sum c H(u; z) H(v; zb), u, v words, c in MZVs."""
    return [(tuple(u), tuple(v), c) for u, v, c in _core.sv_expansion(_w(word))]


def sv_expand(expr):
    """Every svhpl/svmpl call of expr replaced by its expansion in hpl(z, .) hpl(conjugate(z), .)."""
    return _core.sv_expand(_as_expr(expr))


def sv_coefficients(expr, z, convention: str = "H", zbar=None) -> dict:
    """{word: c} with expr = sum c svhpl(z, word) (or svmpl for "G"). expr may mix svhpl/svmpl heads of z (and of
    1 - z, 1/z, z/(z - 1), 1 - 1/z, 1/(1 - z) and of the conjugates), hpl(z, .), hpl(zbar, .), log z, log(1 - z) and
    their conjugates, with z-free coefficients. The single-valued combination is read off from its holomorphic part
    (the H(u; z) H(; zbar) terms); raises E_NOT_SINGLE_VALUED if the rest does not match."""
    z, zb = _zb(z, zbar)
    return {tuple(w): c for w, c in _core.sv_coefficients(_as_expr(expr), z, zb, convention)}


def sv_reduce(expr, z, convention: str = "H", zbar=None):
    """expr as a sum of svhpl(z, w) (or svmpl(z, w) for convention "G") with z-free coefficients (sv_coefficients).
    Single-valued polylogarithms with z in the letters, such as svmpl(1, 0, 1, z/(z-1)), are accepted (sv_fibration)."""
    z, zb = _zb(z, zbar)
    expr = _as_expr(expr)
    try:
        return _core.sv_reduce(expr, z, zb, convention)
    except UnsupportedDomainError:
        try:
            f = _core.svg_fibration(expr, z, zb)
        except UnsupportedDomainError:
            f = expr
        if f == expr:
            raise
    return _core.sv_reduce(f, z, zb, convention)


def is_single_valued(expr, z, zbar=None) -> bool:
    """Whether expr (as for sv_coefficients) is a single-valued combination of HPLs of z and zbar."""
    z, zb = _zb(z, zbar)
    return _core.sv_is_single_valued(_as_expr(expr), z, zb)


def sv_shuffle(expr):
    """Products of svhpl/svmpl calls with the same argument as sums of single ones (shuffle product). Sums are
    distributed; everything without svhpl/svmpl is an opaque coefficient."""
    return _core.svg_shuffle(_as_expr(expr))


_KINDS = ("1-z", "1/z", "z/(z-1)", "1-1/z", "1/(1-z)", "conj")


def sv_transform_table(word, kind: str, convention: str = "H") -> dict:
    """{v: c} with L_word(phi(z)) = sum c_v L_v(z), both in the convention; kind is one of "1-z", "1/z", "z/(z-1)",
    "1-1/z", "1/(1-z)" or "conj" (z -> zbar). Constants are fixed by the regularised values at 1 (1 - z at z = 0,
    1/z at z = 1); z/(z-1) needs none; conj is read off from the antiholomorphic part."""
    return {tuple(v): c for v, c in _core.sv_transform_table(_w(word), str(kind), convention)}


def sv_transform(word, z, kind: str, convention: str = "H"):
    """L_word(phi(z)) as a sum of svhpl(z, v) (svmpl for "G"); kind as in sv_transform_table."""
    return _core.sv_transform(_w(word), _as_expr(z), str(kind), convention)


def sv_rewrite(expr, z, zbar=None):
    """Every svhpl/svmpl(phi(z), w) and svhpl/svmpl(phi(zbar), w) of expr, phi one of the six maps of the sphere
    with three punctures (and the identity), written as a sum of svhpl/svmpl(z, v)."""
    z, zb = _zb(z, zbar)
    return _core.sv_rewrite(_as_expr(expr), z, zb)


def sv_at_one(word, convention: str = "H", basis: str = "mzv"):
    """The shuffle-regularised L_word(1) (single-valued MZVs; weights 1, 2 and 4 vanish): reduced MZVs, or basis
    "zetaSV" for a polynomial in zetaSV(...)."""
    return _core.sv_at_one(_w(word), convention, basis)


def sv_expansion_at_zero(word, convention: str = "H") -> list:
    """L_word(z) = sum_p L^p sum c H(u; z) H(v; zbar), L = log|z|^2, u and v without trailing zeros:
    [(p, u, v, c)]."""
    return [(p, tuple(u), tuple(v), c) for p, u, v, c in _core.sv_expansion_at_zero(_w(word), convention)]


def sv_series(word, z, point="0", L=None, convention: str = "H", zbar=None):
    """The expansion of L_word(z) around point "0" (in hpl(z, u) hpl(zbar, v), L = log|z|^2), "1" (in hpl(1 - z, .),
    L = log|1 - z|^2) or "inf" (in hpl(1/z, .), L = -log|z|^2), with u, v without trailing zeros; L defaults to
    the symbol L."""
    from .api import symbol
    z, zb = _zb(z, zbar)
    L = symbol("L") if L is None else _as_expr(L)
    return _core.sv_series(_w(word), z, str(point), L, zb, convention)


def sv_diagonal(word, n, L=None, convention: str = "H"):
    """sum_p L^p [z^n zbar^n] of the expansion at 0 for n >= 1, in powers of 1/n and zSum(n - 1, ...)
    (products of nested sums stuffled)."""
    from .api import symbol
    L = symbol("L") if L is None else _as_expr(L)
    return _core.sv_diagonal(_w(word), _as_expr(n), L, convention)


def sv_dz(expr, z, convention: str = "H"):
    """The Wirtinger derivative d/dz of a single-valued combination (svhpl(z, a w) -> f_a(z) svhpl(z, w))."""
    return _core.sv_dz(_as_expr(expr), _as_expr(z), convention)


def sv_dzbar(expr, z, convention: str = "H"):
    """The Wirtinger derivative d/dzbar: dL/dzbar = L (x0/zbar + y1/(1 - zbar)), y1 the conjugated letter."""
    return _core.sv_dzbar(_as_expr(expr), _as_expr(z), convention)


def kn_shift(expr, z, s, t, kind: str = "z", convention: str = "H"):
    """Integration by parts with the Koba-Nielsen measure |z|^(2s-2) |1-z|^(2t-2) d^2z: an integrand g (in svhpl(z, .)
    with coefficients rational in s, t) with int |z|^2 f = int g (kind "z") or int |1 - z|^2 f = int g (kind "1-z").
    On generating series zL ~ A^-1 (s + x0) L, zbar L ~ L (s + x0) B^-1, A = s + t + x0 - x1, B = s + t + x0 - y1."""
    return _core.kn_shift(_as_expr(expr), _as_expr(z), _as_expr(s), _as_expr(t), str(kind), convention)


def kn_crossing(expr, z, s, t, kind: str, convention: str = "H"):
    """The folded crossing maps. With A(s, t) = int f, an integrand g for the same measure with int g = A(t, s)
    (kind "st": z -> 1 - z), A(u, t) ("su": z -> 1/z and the |z|^2 shift) or A(s, u) ("tu": z -> z/(z - 1) and the
    |1 - z|^2 shift), u = -s - t."""
    return _core.kn_crossing(_as_expr(expr), _as_expr(z), _as_expr(s), _as_expr(t), str(kind), convention)


def kn_symmetrize(expr, z, convention: str = "H"):
    """(f(z) + f(zbar))/2 in svhpl(z, .): the measure is symmetric under z -> zbar, so z <-> zbar-odd parts
    integrate to zero."""
    return _core.kn_symmetrize(_as_expr(expr), _as_expr(z), convention)


def hpl_coefficient(word, n):
    """[x^n] H(word; x) for a word without trailing zeros: n^-m1 zSum(n - 1, m2, ..., mk) (m-notation)."""
    return _core.hpl_coefficient(_w(word), _as_expr(n))


def zsum_generating(b, x):
    """sum_{n >= 0} zSum(n, b) x^n = H(w(b); x)/(1 - x)."""
    return _core.zsum_generating(_w(b), _as_expr(x))


def zsum_stuffle(expr):
    """Products of zSum calls with the same upper bound as sums of single ones (stuffle)."""
    return _core.zsum_stuffle(_as_expr(expr))


def zeta_reg(n: int, b, eps):
    """zeta(n + 2 eps, b1, ..., bk) = sum_{m1 > m2 > ...} m1^-(n + 2 eps) m2^-b1 ... analytically continued to n <= 1,
    as a Laurent polynomial in eps through eps^0 (EulerGamma kept): arXiv:2607.21139 App. D, (D.12) for n <= 0,
    (D.14)-(D.15) for n = 1 (shuffle-regularised MZVs)."""
    return _core.zeta_reg(int(n), _w(b), _as_expr(eps))


def nones(word) -> int:
    """The number of letters 1 in word (svmpl(z, w) = (-1)^nones(w) svhpl(z, w))."""
    return _core.sv_ones(_w(word))


def word_orbit(word) -> list:
    """The orbit of word under reversal and 0 <-> 1."""
    return [tuple(w) for w in _core.sv_word_orbit(_w(word))]


def canonical_word(word) -> tuple:
    """The smallest word of the orbit under reversal and 0 <-> 1 (for building ansaetze)."""
    return tuple(_core.sv_canonical_word(_w(word)))

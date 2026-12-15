"""Feynman graphs in parametric form, after HyperInt (E. Panzer, arXiv:1403.3385) and Bogner-Weinzierl
(arXiv:1002.3458): graph polynomials from edge lists, and Brown's polynomial reduction for linear reducibility
(C++: cpp/feynman/graph.hpp).

>>> from wolfsymb.feynman_graph import *
>>> box = [(1, 2), (2, 3), (3, 4), (4, 1)]
>>> graph_polynomial(box)                       # x1 + x2 + x3 + x4
>>> second_polynomial(box, momenta={1: "p1", 2: "p2", 3: "p3", 4: "p4"},
...                   kinematics={"p1^2": 0, "p2^2": 0, "p3^2": 0, "p1*p2": "s/2", ...})
>>> linear_reducible_orders([graph_polynomial(box), ...], ["x1", "x2", "x3"])

Vertices are numbered from 1; edge e carries the Schwinger parameter x_e (default symbols x1, x2, ...).
"""

from __future__ import annotations

from . import _core
from .api import _as_expr, parse, symbol

__all__ = ["graph_polynomial", "second_polynomial", "forest_polynomial", "polynomial_reduction",
           "linear_reducible_orders", "is_linearly_reducible", "feynman_parametric", "feynman_integral"]


def _edges(edges):
    return [(int(u), int(v)) for u, v in edges]


def _x(edges, x):
    if x is None:
        return [symbol(f"x{i + 1}") for i in range(len(edges))]
    return [_as_expr(parse(v) if isinstance(v, str) else v) for v in x]


def _e(v):
    return _as_expr(parse(v) if isinstance(v, str) else v)


def graph_polynomial(edges, x=None):
    """psi = sum over spanning trees T of prod_{e not in T} x_e (the first Symanzik polynomial)."""
    return _core.graph_polynomial(_edges(edges), _x(edges, x))


def second_polynomial(edges, x=None, momenta=None, kinematics=None, masses=None):
    """phi = sum over spanning 2-forests (T1, T2) of q(T1)^2 prod_{e not in F} x_e + psi sum_e x_e m_e^2, Euclidean
    signs as HyperInt's secondPolynomial. momenta: {vertex: momentum}; kinematics: {product: value} for the
    products p_i*p_j, p_i^2 (others stay symbolic); masses: one per edge."""
    mom = [(int(v), _e(p)) for v, p in (momenta or {}).items()]
    kin = [(_e(k), _e(v)) for k, v in (kinematics or {}).items()]
    ms = [_e(m) for m in masses] if masses else []
    return _core.second_polynomial(_edges(edges), _x(edges, x), mom, kin, ms)


def forest_polynomial(edges, parts, x=None):
    """The spanning forest polynomial Phi^P (Brown-Yeats): forests with one tree per part of P, each tree
    containing exactly its part, weighted by prod_{e not in F} x_e."""
    return _core.forest_polynomial(_edges(edges), _x(edges, x), [[int(v) for v in P] for P in parts])


def polynomial_reduction(polys, variables, fubini: bool = True, max_size: int = -1) -> dict:
    """Brown's polynomial reduction: {tuple of eliminated variables: list of polynomials, or None when no
    variable of the set can be eliminated linearly}. fubini=True: every subset (up to max_size), the Fubini
    intersection over the last variable; fubini=False: the prefixes of `variables` in that order."""
    out = {}
    for vs, ok, ps in _core.polynomial_reduction([_e(p) for p in polys], [_e(v) for v in variables], fubini, max_size):
        out[tuple(vs)] = list(ps) if ok else None
    return out


def linear_reducible_orders(polys, variables, limit: int = 1) -> list:
    """Integration orders of all variables in which every reduction step is linear (Fubini reduction), at most
    limit of them (0: all). An empty list: no such order (the integrand may still be reducible after a change of
    variables, or the reduction contains spurious polynomials)."""
    return [list(o) for o in _core.linear_reducible_orders([_e(p) for p in polys], [_e(v) for v in variables], int(limit))]


def is_linearly_reducible(polys, variables) -> bool:
    """Whether some order of the variables is linearly reducible."""
    return bool(linear_reducible_orders(polys, variables, 1))


def feynman_parametric(edges, momenta=None, kinematics=None, masses=None, powers=None, dim="4 - 2*eps", eps="eps",
                       numerics=None):
    """(prefactor, integrand, variables) of the Euclidean integral
    prod_l int d^D k_l/pi^(D/2) prod_e 1/(q_e^2 + m_e^2)^(nu_e) = prefactor * int_(0,oo)^n integrand,
    prefactor = gamma(w)/prod gamma(nu_e), w = sum nu - L D/2, integrand = prod x_e^(nu_e - 1) psi^(w - D/2) phi^(-w),
    projective: the caller sets one variable to 1 (Cheng-Wu). momenta, kinematics, masses: second_polynomial."""
    from .api import expand, gamma
    n = len(edges)
    xs = _x(edges, None)
    nu = [_e(p) for p in (powers or [1] * n)]
    loops = n - len({v for e in _edges(edges) for v in e}) + 1
    d = _e(dim)
    total = _e(0)
    for p in nu:
        total = total + p
    w = expand(total - loops * d / 2)
    psi = graph_polynomial(edges)
    phi = second_polynomial(edges, momenta=momenta, kinematics=kinematics, masses=masses)
    f = psi ** expand(w - d / 2) * phi ** expand(-w)
    pref = gamma(w)
    for x, p in zip(xs, nu):
        pref = pref / gamma(p)
        f = f * x ** expand(p - 1)
    return pref, f, xs


def feynman_integral(edges, momenta=None, kinematics=None, masses=None, powers=None, dim="4 - 2*eps", eps="eps",
                     eps_order: int = 0, normalization="exp(L*eps*EulerGamma)", keep=None):
    """The Laurent expansion through eps^eps_order of the Euclidean Feynman integral (feynman_parametric) times
    normalization (L: the number of loops; default exp(L eps gamma_E)), from the parametric representation: divergences
    removed by partial integration, the expansion integrated into multiple polylogarithms (hyperlog.hyperint_eps).
    The kinematic symbols are positive; the result is in their fibration basis (keep: an explicit list of variables,
    () to treat all as parameters). For connected graphs that are linearly reducible, with edge powers integer at
    eps = 0.

    >>> feynman_integral([(1, 2), (1, 2)], momenta={1: "p", 2: "-p"}, kinematics={"p^2": 1})   # 1/eps + 2 + O(eps)
    """
    from .api import substitute
    from .errors import UnsupportedDomainError
    from .hyperlog import hyperint_eps
    pref, f, xs = feynman_parametric(edges, momenta, kinematics, masses, powers, dim, eps)
    loops = len(edges) - len({v for e in _edges(edges) for v in e}) + 1
    norm = substitute(_e(normalization), {symbol("L"): _e(loops)})
    psi = graph_polynomial(edges)
    phi = second_polynomial(edges, momenta=momenta, kinematics=kinematics, masses=masses)
    one, choice = _e(1), None
    for i in reversed(range(len(xs))):  # Cheng-Wu: the edge set to 1, the first that leaves a linearly reducible order
        rest = xs[:i] + xs[i + 1:]
        polys = [p for p in (substitute(q, {xs[i]: one}) for q in (psi, phi))]
        if not rest or is_linearly_reducible(polys, rest):
            choice = i
            break
    if choice is None:
        choice = len(xs) - 1
    rest = xs[:choice] + xs[choice + 1:]
    f = substitute(f, {xs[choice]: one})
    if keep is not None:
        return hyperint_eps(norm * pref * f, rest, eps, eps_order, keep=keep)
    # the kinematic symbols as the last variables of the fibration basis; m^2 as one variable if only m^2 occurs
    from .api import coefficients, expand, free_symbols
    names = {str(x) for x in xs}
    syms = sorted((v for v in free_symbols(phi) if str(v) not in names), key=str)
    fwd, back = {}, {}
    for m in syms:
        degs = [ex[0] for ex in coefficients(expand(phi), [m])]
        if any(degs) and all(k % 2 == 0 for k in degs):
            q = symbol(f"{m}Squared")
            fwd[m], back[q] = q ** _e("1/2"), m ** 2
    f = substitute(f, fwd)
    norm = substitute(norm, fwd)
    kin = [next((q for q, v in back.items() if v == m ** 2), m) for m in syms]
    try:
        r = hyperint_eps(norm * pref * f, rest, eps, eps_order, keep=kin)
    except UnsupportedDomainError as ex:
        if getattr(ex, "code", "") not in ("E_NOT_LINEARLY_REDUCIBLE", "E_CONTOUR") or not kin:
            raise
        r = hyperint_eps(norm * pref * f, rest, eps, eps_order)  # the kinematics as parameters
    return r.map_coefficients(lambda c: substitute(c, back)) if back else r

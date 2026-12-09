"""Integration-by-parts reduction of Feynman integrals to master integrals (C++: cpp/ibp).

    I(a_1, ..., a_N) = ∫ prod_l d^d k_l / prod_b D_b^(a_b)

with the propagators D_b taken literally (D = q^2 - m^2 or q^2 + m^2: the identities do not depend on the
signature). Kinematic invariants and masses are rational numbers or linear forms in symbols (s/2, -(s + t)/2, msq;
use a symbol for m^2); the reduction is exact in d and in the symbols (multivariate reconstruction).

>>> from wolfsymb import symbols
>>> from wolfsymb.ibp import Family
>>> k, p = symbols("k p")
>>> bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})
>>> r = bubble.reduce([(1, 2), (2, 2)])
>>> r.masters                     # [(1, 1)]
>>> r.rule((1, 2))                # {(1, 1): -(d - 3)/3}

Method: Laporta's algorithm (hep-ph/0102033) over finite fields with probe-based equation selection (as Kira,
FiniteFlow), Thiele reconstruction in d, zero sectors by the Lee–Pomeransky criterion and sector symmetries from
the Symanzik polynomials (Pak). See docs_external/ibp.md for the conventions and credits.
"""

from __future__ import annotations

from . import _core
from .api import _as_expr, symbol

__all__ = ["Family", "Reduction"]


class Reduction:
    """The result of Family.reduce: masters, the reduction of each target, zero sectors and statistics."""

    def __init__(self, targets, masters, coefficients, zero_sectors, stats):
        self.targets = [tuple(t) for t in targets]
        self.masters = [tuple(m) for m in masters]
        self.coefficients = coefficients
        self.zero_sectors = list(zero_sectors)
        self.stats = dict(stats)

    def rule(self, target) -> dict:
        """{master: coefficient} for one target (coefficients are rational functions of d)."""
        t = self.targets.index(tuple(target))
        return {m: c for m, c in zip(self.masters, self.coefficients[t]) if str(c) != "0"}

    def rules(self) -> dict:
        return {t: self.rule(t) for t in self.targets}

    def __repr__(self):
        return f"Reduction({len(self.targets)} targets -> {len(self.masters)} masters)"


class Family:
    """An integral family: loop momenta, independent external momenta, the N = L(L+1)/2 + L E propagators
    (irreducible numerators included) and the kinematics {(p_i, p_j): value} for every pair of external momenta."""

    def __init__(self, loop, external, propagators, kinematics=None):
        self.loop = [_as_expr(k) for k in loop]
        self.external = [_as_expr(p) for p in external]
        self.propagators = [_as_expr(D) for D in propagators]
        kin = []
        index = {str(p): i for i, p in enumerate(self.external)}
        for key, value in (kinematics or {}).items():
            a, b = key
            i, j = index[str(_as_expr(a))], index[str(_as_expr(b))]
            kin.append((min(i, j), max(i, j), _as_expr(value)))
        self._kin = kin

    def _args(self):
        return self.loop, self.external, self.propagators, self._kin

    def reduce(self, targets, d=None, max_dots: int = -1, max_numerator: int = -1, threads: int = 0,
               symmetries: int = 2, syzygy_degree: int = 0, laporta: bool = True) -> Reduction:
        """Reduce the target integrals (index tuples) to masters. Seeds: every non-zero subsector of the targets'
        sectors with at most max_dots extra powers and max_numerator numerator powers (default: as the targets).
        symmetries: 0 none, 1 sector maps for numerator-free integrals, 2 also with numerators (loop-momentum maps).
        syzygy_degree > 0 adds IBP relations without dots from Baikov syzygies of that degree in every sector;
        laporta=False drops the standard seeds (numeric kinematics only for syzygies)."""
        d = d if d is not None else symbol("d")
        targets = [list(map(int, t)) for t in targets]
        masters, coeffs, zeros, stats = _core.ibp_reduce(*self._args(), targets, d, int(max_dots), int(max_numerator),
                                                         int(threads), int(symmetries),
                                                         int(syzygy_degree), bool(laporta))
        return Reduction(targets, masters, coeffs, zeros, stats)

    def sector_is_zero(self, sector) -> bool:
        """Whether a sector (an index tuple, or a bit mask: bit b set when a_b > 0) is scaleless."""
        if not isinstance(sector, int):
            sector = sum(1 << b for b, a in enumerate(sector) if a > 0)
        return _core.ibp_sector_is_zero(*self._args(), int(sector))

    def symanzik(self, x=None):
        """(U, F): the Symanzik polynomials in Feynman parameters x_1..x_N (symbols x1.. by default)."""
        x = x or [symbol(f"x{b + 1}") for b in range(len(self.propagators))]
        return _core.ibp_symanzik(*self._args(), [_as_expr(v) for v in x])

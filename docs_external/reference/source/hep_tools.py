"""Reference sources: tools for multiloop computations (IBP reduction; symbols, intersection numbers and
Feynman-integral differential equations follow)."""

from build_reference import entry

SETUP = "from wolfsymb import symbols\nfrom wolfsymb.ibp import Family\nk, p = symbols('k p')\n"

IBP_CREDITS = """
- Integration by parts: K. G. Chetyrkin, F. V. Tkachov, *Integration by parts: the algorithm to calculate
  β-functions in 4 loops*, Nucl. Phys. B 192 (1981) 159; F. V. Tkachov, Phys. Lett. B 100 (1981) 65.
- Laporta's algorithm: S. Laporta, *High-precision calculation of multiloop Feynman integrals by difference
  equations*, Int. J. Mod. Phys. A 15 (2000) 5087, [hep-ph/0102033](https://arxiv.org/abs/hep-ph/0102033).
- Finite fields and functional reconstruction: A. von Manteuffel, R. M. Schabinger,
  [arXiv:1406.4513](https://arxiv.org/abs/1406.4513); T. Peraro, [arXiv:1608.01902](https://arxiv.org/abs/1608.01902)
  and *FiniteFlow*, [arXiv:1905.08019](https://arxiv.org/abs/1905.08019); J. Klappert, F. Lange, *FireFly*,
  [arXiv:1904.00009](https://arxiv.org/abs/1904.00009), [arXiv:2004.01463](https://arxiv.org/abs/2004.01463).
- Equation selection by a numeric probe, as in *Kira*: P. Maierhöfer, J. Usovitsch, P. Uwer,
  [arXiv:1705.05610](https://arxiv.org/abs/1705.05610); J. Klappert, F. Lange, P. Maierhöfer, J. Usovitsch,
  [arXiv:2008.06494](https://arxiv.org/abs/2008.06494); F. Lange, J. Usovitsch, Z. Wu (Kira 3),
  [arXiv:2505.20197](https://arxiv.org/abs/2505.20197).
- Zero sectors: R. N. Lee, A. A. Pomeransky, *Critical points and number of master integrals*,
  [arXiv:1308.6676](https://arxiv.org/abs/1308.6676); R. N. Lee, *LiteRed*, [arXiv:1212.2685](https://arxiv.org/abs/1212.2685),
  [arXiv:1310.1145](https://arxiv.org/abs/1310.1145).
- Sector symmetries from the Symanzik polynomials: A. Pak, [arXiv:1111.0868](https://arxiv.org/abs/1111.0868).
- Related public reducers: FIRE (A. V. Smirnov, F. S. Chuharev, M. Zeng, [arXiv:1901.07808](https://arxiv.org/abs/1901.07808),
  [arXiv:2311.02370](https://arxiv.org/abs/2311.02370)), Reduze 2 (A. von Manteuffel, C. Studerus,
  [arXiv:1201.4330](https://arxiv.org/abs/1201.4330)), NeatIBP ([arXiv:2305.08783](https://arxiv.org/abs/2305.08783)),
  Blade ([arXiv:2405.14621](https://arxiv.org/abs/2405.14621)).
"""

GUIDE = dict(
    name="multiloop",
    title="Multiloop Feynman integrals",
    summary="""
Tools for multiloop computations in quantum field theory: integration-by-parts reduction of Feynman integrals to
master integrals, Symanzik polynomials and scaleless sectors. Symbol calculus, intersection numbers of twisted
cohomology and canonical differential equations are being added.
""",
    sections=[
        ("IBP reduction", ["ibp.Family", "ibp.Family.reduce", "ibp.Family.sector_is_zero", "ibp.Family.symanzik"]),
    ],
    tutorial="""
```python
from wolfsymb import symbols
from wolfsymb.ibp import Family
k, p1, p2 = symbols("k p1 p2")
tri = Family([k], [p1, p2], [k**2, (k + p1)**2, (k + p1 + p2)**2],
             {(p1, p1): 0, (p2, p2): 0, (p1, p2): 5/2})     # s = (p1 + p2)^2 = 5
r = tri.reduce([(1, 1, 1)])
r.masters                                    # [(1, 0, 1)]: the bubble in s
r.rule((1, 1, 1))                            # {(1, 0, 1): -2 (d - 3)/(5 (d - 4))}
```
""",
)

ENTRIES = [
    entry("ibp.Family", module="wolfsymb.ibp", setup=SETUP,
          usage=[("Family(loop, external, propagators, kinematics)", "an integral family I(a) = ∫ Π d^d k / Π D_b^(a_b): loop momenta, independent external momenta, the N = L(L+1)/2 + L E propagators (irreducible numerators included) and the values {(p_i, p_j): number} of all external scalar products.")],
          details=["Propagators are taken literally (D = q² − m² or q² + m²); the IBP identities do not depend on the signature, but the normalisation of the results does.",
                   "Kinematic invariants and masses are rational numbers in this version; results are exact rational functions of d."],
          examples={"Basic examples": ["bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})\nbubble.reduce([(1, 2)]).rules()"]},
          algorithms=IBP_CREDITS,
          related=["ibp.Family.reduce"], guides=["multiloop"]),

    entry("ibp.Family.reduce", module="wolfsymb.ibp", setup=SETUP + "bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})\n",
          usage=[("family.reduce(targets)", "the reduction of each target index tuple to master integrals, exact in d."),
                 ("family.reduce(targets, d=symbol('D'), max_dots=r, max_numerator=s, threads=n)", "another symbol for the dimension, the seed limits, the parallel samples.")],
          details=["Laporta's algorithm: IBP identities on seeds in every non-zero subsector of the targets (extra powers ≤ max_dots, numerator powers ≤ max_numerator, by default those of the targets), integrals ordered by lines, sector, dots and numerators, elimination from the most complex integral down.",
                   "Over finite fields: a numeric probe selects the independent equations; samples in d over several 62-bit primes; Thiele interpolation in d, Chinese remaindering and rational reconstruction, confirmed on an extra prime.",
                   "Zero (scaleless) sectors by the Lee–Pomeransky criterion; sectors whose Symanzik polynomials agree up to relabelling are identified (integrals without numerators).",
                   "Masters are reported as far as the targets need them. The result has `masters`, `rule(t)`, `rules()`, `zero_sectors` and `stats`."],
          examples={"Basic examples": ["r = bubble.reduce([(1, 2), (2, 2)])\n(r.masters, r.rules())"],
                    "Options": ["from wolfsymb import symbol\nbubble.reduce([(1, 2)], d=symbol('D'), max_dots=2, max_numerator=1, threads=2).rules()"],
                    "Scope": ["t = Family([k], [], [k**2 - 2])\nt.reduce([(2,), (3,)]).rules()",
                              "k1, k2 = symbols('k1 k2')\nsun = Family([k1, k2], [p], [k1**2 - 1, k2**2 - 1, (k1 + k2 + p)**2 - 1, (k1 + p)**2, (k2 + p)**2], {(p, p): 3})\nsun.reduce([(2, 1, 1, 0, 0)]).masters"]},
          algorithms=IBP_CREDITS,
          related=["ibp.Family", "ibp.Family.sector_is_zero"], guides=["multiloop"]),

    entry("ibp.Family.sector_is_zero", module="wolfsymb.ibp", setup=SETUP + "bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})\n",
          usage=[("family.sector_is_zero(sector)", "whether a sector (an index tuple, or a bit mask with bit b set when a_b > 0) is scaleless.")],
          details=["Lee–Pomeransky: the sector is zero when Σ c_b x_b ∂_b(U + F) = U + F has a solution c on the sector's Feynman parameters."],
          examples={"Basic examples": ["(bubble.sector_is_zero((1, 1)), bubble.sector_is_zero((0, 1)))"]},
          related=["ibp.Family.symanzik"], guides=["multiloop"]),

    entry("ibp.Family.symanzik", module="wolfsymb.ibp", setup=SETUP + "bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})\n",
          usage=[("family.symanzik()", "(U, F), the Symanzik polynomials in the Feynman parameters x1, …, xN."),
                 ("family.symanzik(x)", "in the given symbols.")],
          details=["Σ x_b D_b = k^T A k + 2 B·k + C: U = det A, F = Σ adj(A)_{ll'} B_l·B_l' − C U (the sign convention of the propagators as given)."],
          examples={"Basic examples": ["bubble.symanzik()"]},
          related=["ibp.Family.sector_is_zero"], guides=["multiloop"]),
]

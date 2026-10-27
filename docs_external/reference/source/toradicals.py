"""Roots in radicals: ToRadicals (core plan C1b)."""
from build_reference import entry

G = ["algebraic-numbers"]
SETUP = "from wolfsymb import *\nfrom wolfsymb.algebraic import *\nfrom wolfsymb.toradicals import *\nx = symbol('x')"
CREDITS = """
- Cubic and quartic roots: Cardano and Ferrari, in the real-radical form for one real root and the complex form
  otherwise (casus irreducibilis), as Mathematica prints them; every candidate is compared with the indexed `root`
  by exact FLINT `qqbar` equality (F. Johansson, *Calcium: computing in exact real and complex fields*, ISSAC 2021).
- Roots of unity and cyclotomic fields: Gauss periods and Gauss-Lagrange resolvents along the chain of prime-index
  subgroups of (Z/p)^* (C. F. Gauss, *Disquisitiones Arithmeticae*, 1801; H. Weber, *Lehrbuch der Algebra*, 1895).
  Elements of Q(zeta_n) are found by integer-relation search (H. R. P. Ferguson, D. H. Bailey, *A polynomial time,
  numerically stable integer relation algorithm*, 1992; PSLQ via mpmath) and then verified exactly.
- Solvable quintics: D. S. Dummit, *Solving solvable quintics*, Math. Comp. 57 (1991) 387-401; the Galois group is
  decided by resolvents (R. P. Stauduhar, *The determination of Galois groups*, Math. Comp. 27 (1973); K. Soicher,
  J. McKay, *Computing Galois groups over the rationals*, J. Number Theory 20 (1985)). Reimplemented from the papers.
"""
ENTRIES = [
    entry("to_radicals", [("to_radicals(expr, budget=4000)", "replace each root object by an exact expression in radicals when one is found.")],
          module="wolfsymb.toradicals", aliases=["toRadicals"], guides=G, setup=SETUP,
          returns="expression; root objects without a verified radical form (or larger than budget leaves) are left unchanged",
          algorithms=CREDITS,
          details=["Degree 1 and 2 give rationals and square roots; roots of unity and binomials `x^n - a` give `(-1)^(j/n)` times a real root; degrees 3 and 4 give Cardano and Ferrari radicals, with real cube roots when the cubic has one real root. Polynomials of the form g(x^k) and palindromic polynomials reduce to smaller degrees, and elements of cyclotomic fields (`2 cos(2 pi/17)`, `2 cos(2 pi/13)`) are written through the Gauss-period radicals of the prime roots of unity (primes up to 19). The branch is always the indexed one: the result is proved equal to the root by exact algebraic-number equality.",
                   "Irreducible quintics and higher degrees stay `root` objects (no radical form exists for most of them). `Root` objects nested in larger expressions are replaced one by one."],
          examples={"Basic examples": ["to_radicals(root(x**3 - 2, 1))", "to_radicals(root(x**3 + x + 1, 1))", "to_radicals(root(x**4 - 2, 3))", "%ws\ntoRadicals(root(x^3 - 3*x + 1, 1))"],
                    "Roots of unity": ["to_radicals(root(x**4 + x**3 + x**2 + x + 1, 2))"],
                    "Not solvable in radicals": ["to_radicals(root(x**5 - x + 1, 1))"]},
          related=["root", "roots", "root_reduce", "denest_radicals"]),
]

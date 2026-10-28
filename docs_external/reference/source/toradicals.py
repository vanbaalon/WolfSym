"""Roots in radicals: ToRadicals (core plan C1b)."""
from build_reference import entry

G = ["algebraic-numbers"]
SETUP = "from wolfsymb import *\nfrom wolfsymb.algebraic import *\nfrom wolfsymb.toradicals import *\nx = symbol('x')"
CREDITS = """
- Cubic and quartic roots: Cardano and Ferrari (G. Cardano, *Ars Magna*, 1545), in the real-radical form for one
  real root and the complex form otherwise (casus irreducibilis), as Mathematica prints them; for quartics a rational
  root of the resolvent cubic is used when there is one (square roots only). Every candidate is compared with the
  indexed `root` by exact FLINT `qqbar` equality (F. Johansson, *Calcium: computing in exact real and complex
  fields*, ISSAC 2021).
- Roots of unity and cyclotomic fields: Lagrange resolvents (J.-L. Lagrange, *Réflexions sur la résolution
  algébrique des équations*, 1771) and Gauss periods (C. F. Gauss, *Disquisitiones Arithmeticae*, 1801, section VII);
  Gauss and Jacobi sums, tau(chi)^n = chi(-1) p J(chi, chi) ... J(chi, chi^(n-2)) (C. G. J. Jacobi, 1837;
  B. C. Berndt, R. J. Evans, K. S. Williams, *Gauss and Jacobi Sums*, Wiley 1998; K. Ireland, M. Rosen, *A Classical
  Introduction to Modern Number Theory*, ch. 8); the radical tower for roots of unity (H. Weber, *Lehrbuch der
  Algebra*, 1895; the Jacobi-sum formulation as in Weber's improved Gauss algorithm, Maple Application 7067, 2008,
  reimplemented from the mathematics). Elements of Q(zeta_n) (Kronecker-Weber) are found by integer-relation search
  (H. R. P. Ferguson, D. H. Bailey, *A polynomial time, numerically stable integer relation algorithm*, 1992; PSLQ via
  mpmath) and verified exactly.
- Solvable quintics: D. S. Dummit, *Solving solvable quintics*, Math. Comp. 57 (1991) 387-401 (the F20 resolvent
  sextic and the Lagrange-resolvent structure; the quantities are computed and certified here instead of using the
  closed forms); Galois groups by relative resolvents (R. P. Stauduhar, *The determination of Galois groups*,
  Math. Comp. 27 (1973); L. Soicher, J. McKay, J. Number Theory 20 (1985)); the exact certificate uses a primitive
  element (R. Loos, *Computing in algebraic extensions*, 1983). Reimplemented from the papers; no GPL code.
- Solvable imprimitive polynomials of degree 6 to 10 (sextics, octics, nonics, ...): the subfield tower of a block
  system of the Galois group (Galois correspondence; block systems by M. D. Atkinson, *An algorithm for finding the
  blocks of a permutation group*, Math. Comp. 29 (1975)), the relative polynomial of a block written over the
  subfield by interpolation over the conjugate blocks and checked by exact division in Q[t]/(m_beta), and the
  quadratic, Cardano or Ferrari formula over the subfield (Lagrange resolvents of the block action); Galois groups
  and the root labelling from `galois_group` (Stauduhar; C. Fieker, J. Klüners, LMS J. Comput. Math. 17 (2014)).
"""
ENTRIES = [
    entry("to_radicals", [("to_radicals(expr, budget=4000, unity=\"power\")",
                           "replace each root object by an exact expression in radicals when one is found.")],
          module="wolfsymb.toradicals", aliases=["toRadicals"], guides=G, setup=SETUP,
          returns="expression; root objects without a verified radical form (or with more than budget distinct "
                  "subexpressions) are left unchanged",
          options={"budget": "the largest result accepted, counted as distinct subexpressions (dag_size; the tree "
                             "that leaf_count measures can be much larger for nested cyclotomic radicals)",
                   "unity": "\"power\" (default) writes roots of unity and cyclotomic numbers as powers (-1)^(a/b), "
                            "as Mathematica does; \"radicals\" writes them in nested radicals of rational numbers "
                            "(Gauss periods, Gauss and Jacobi sums)"},
          algorithms=CREDITS,
          trust="every result is proved equal to the indexed root: by qqbar equality, or (nested cyclotomic radicals, "
                "quintics) by exact identities checked in a number field plus a root-of-unity choice with a "
                "certified separation, or (subfield towers) by the exact division g | f over the subfield plus the "
                "fact that every branch of the formula is a root of g, the root then identified numerically "
                "against the separated roots of f",
          details=["Degree 1 and 2 give rationals and square roots; roots of unity and binomials `x^n - a` give "
                   "`(-1)^(j/n)` times a real root; degrees 3 and 4 give Cardano and Ferrari radicals, with real cube "
                   "roots when the cubic has one real root and square roots only for abelian quartics. Polynomials "
                   "of the form g(x^k) and palindromic polynomials reduce to smaller degrees, and elements of "
                   "cyclotomic fields (`2 cos(2 pi/p)` for every prime p, which Mathematica 15 keeps as `Root`) "
                   "are written through roots of unity.",
                   "Quintics with a solvable Galois group (C5, D5, F20) are solved by Lagrange resolvents along the "
                   "cyclic order fixed by Dummit's resolvent sextic; Mathematica 15 leaves them as `Root`. Unsolvable "
                   "quintics (S5, A5) and higher degrees without structure stay `root` objects.",
                   "Solvable polynomials of degree 6 to 10 with a block system of blocks of size <= 4 (every solvable "
                   "sextic and every solvable octic except AGL(1, 8) and AGammaL(1, 8)) are solved through the "
                   "subfield of a block: beta (degree <= 5) in radicals, then the root as a root of a polynomial of "
                   "degree <= 4 over Q(beta). Mathematica 15 solves 4 of the 29 such corpus rows (only the ones of "
                   "the form g(x^2)); WolfSymb solves all 29 (tests/differential/toradicals).",
                   "A square root of an exactly negative number is written `I sqrt(-A)`, so every result can be "
                   "evaluated in ball arithmetic. `Root` objects nested in larger expressions are replaced one by one."],
          examples={"Basic examples": ["to_radicals(root(x**3 - 2, 1))", "to_radicals(root(x**3 + x + 1, 1))",
                                       "to_radicals(root(x**4 - 10*x**2 + 1, 2))",
                                       "%ws\ntoRadicals(root(x^3 - 3*x + 1, 1))"],
                    "Solvable quintics": ["to_radicals(root(x**5 + 15*x + 12, 1))",
                                          "to_radicals(root(x**5 - 5*x + 12, 1))",
                                          "%ws\ntoRadicals(root(x^5 - 2, 3))"],
                    "Roots of unity and cyclotomic numbers": [
                        "to_radicals(root(x**4 + x**3 + x**2 + x + 1, 2))",
                        "to_radicals(root(x**4 + x**3 + x**2 + x + 1, 2), unity=\"radicals\")",
                        "# 2 cos(2 pi/23), the largest root of its minimal polynomial of degree 11",
                        "c23 = x**11 + x**10 - 10*x**9 - 9*x**8 + 36*x**7 + 28*x**6 - 56*x**5 - 35*x**4 + 35*x**3 "
                        "+ 15*x**2 - 6*x - 1\nto_radicals(root(c23, 11))",
                        "e = to_radicals(root(c23, 11), unity=\"radicals\")\nleaf_count(e), dag_size(e)",
                        "%ws\ntoRadicals(root(x^6 + x^5 + x^4 + x^3 + x^2 + x + 1, 6), unity -> \"radicals\")"],
                    "Options": ["# budget bounds the distinct subexpressions: too small, the root stays",
                                "c19 = x**9 + x**8 - 8*x**7 - 7*x**6 + 21*x**5 + 15*x**4 - 20*x**3 - 10*x**2 + 5*x + 1"
                                "\nto_radicals(root(c19, 9), budget=30, unity=\"radicals\")",
                                "%ws\ntoRadicals(root(x^5 + 15*x + 12, 1), budget -> 100)"],
                    "Solvable sextics and octics": [
                        "# beta + sqrt(beta) with beta^3 = beta + 1: Galois group S4 (6T7), no functional decomposition",
                        "to_radicals(root(x**6 - 2*x**4 - 6*x**3 - 9*x**2 - 4*x + 1, 1))",
                        "# a cubic over Q(sqrt(2)): S3 wr C2",
                        "to_radicals(root(x**6 - 2*x**3 - 2*x**2 + 1, 1))",
                        "# sqrt(2) + sqrt(3) + sqrt(5): the subfield tower is shorter than the decomposition g(x^2)",
                        "to_radicals(root(x**8 - 40*x**6 + 352*x**4 - 960*x**2 + 576, 1))",
                        "e = to_radicals(root(x**8 - 2*x**5 - 11*x**4 - 22*x**3 - 20*x**2 - 6*x + 1, 1))\n"
                        "leaf_count(e), dag_size(e)",
                        "%ws\ntoRadicals(root(x^6 - 2*x^3 - 2*x^2 + 1, 1))"],
                    "Not solvable in radicals": ["to_radicals(root(x**5 - x + 1, 1))"]},
          errors={"E_UNSUPPORTED_DOMAIN": "unity other than \"power\" or \"radicals\""},
          related=["root", "roots", "root_reduce", "denest_radicals", "galois_group", "zeta_expr"]),

    entry("zeta_expr", [("zeta_expr(n)", "exp(2 pi i/n) in nested radicals of rational numbers.")],
          module="wolfsymb.toradicals", guides=G, setup=SETUP, algorithms=CREDITS,
          returns="expression, or None when a prime factor of n exceeds 61",
          details=["Built prime by prime with Lagrange resolvents of Gauss periods (Kummer steps of degree 2 and 3) "
                   "and Gauss sums (degree 5 and up); zeta_p for p <= 31 takes under a second. "
                   "`zeta_power_expr(n, j)` gives exp(2 pi i j/n) and `cyclotomic_element_expr(n, {k: c}, unity)` "
                   "any element sum c zeta_n^k."],
          examples={"Basic examples": ["zeta_expr(5)", "zeta_expr(7)",
                                       "z = zeta_expr(17)\nleaf_count(z), dag_size(z)",
                                       "cyclotomic_element_expr(11, {1: 1, 10: 1}, \"power\")",
                                       "leaf_count(cyclotomic_element_expr(11, {1: 1, 10: 1}, \"radicals\"))"]},
          related=["to_radicals"]),

    entry("dag_size", [("dag_size(expr)", "the number of distinct subexpressions of expr.")],
          module="wolfsymb.toradicals", guides=G, setup=SETUP,
          returns="integer: the size of expr as the hash-consed DAG the kernel stores",
          details=["`leaf_count` counts the expanded tree, so shared subexpressions count once per occurrence there "
                   "and once here; `to_radicals` bounds results by `dag_size`."],
          examples={"Basic examples": ["e = parse('sqrt(2 + sqrt(3)) + 1/sqrt(2 + sqrt(3))')\nleaf_count(e), dag_size(e)"]},
          related=["to_radicals", "leaf_count"]),
]

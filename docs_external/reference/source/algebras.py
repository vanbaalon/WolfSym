"""Reference sources: commutative quotient rings and noncommutative algebras."""

from build_reference import entry

G = ["algebras"]

# ---------------------------------------------------------------- shared text

QR_SETUP = """xp, xm, u, g, x, y, t, a = symbols('xp xm u g x y t a')
R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])
Q = quotient_ring([x], [x**2 - 2])
"""

QR_DEF = r"""
For generators $x_1,\ldots,x_n$ and relations $f_1,\ldots,f_k$,

$$R = K[x_1,\ldots,x_n]\,/\,(f_1,\ldots,f_k),\qquad K = \mathbb{Q}(i)(p_1,\ldots,p_m),$$

where the parameters $p_j$ are all the other symbols that occur. With a reduced Gröbner basis
$G$ of the ideal, every element has a unique normal form $\operatorname{NF}_G(f)$, a $K$-linear
combination of standard monomials (monomials not divisible by any leading monomial of $G$), and
$f = h$ in $R$ exactly when $\operatorname{NF}_G(f) = \operatorname{NF}_G(h)$. The Zhukovsky variable of
integrability, $x + 1/x = u/g$, is the quotient $K[x]/(g x^2 - u x + g)$.
"""

GB_CREDITS = """
- Gröbner bases and Buchberger's algorithm: B. Buchberger, *Ein Algorithmus zum Auffinden der
  Basiselemente des Restklassenringes nach einem nulldimensionalen Polynomideal*, PhD thesis,
  Innsbruck (1965); English translation in J. Symbolic Comput. 41 (2006) 475–511,
  [doi:10.1016/j.jsc.2005.09.007](https://doi.org/10.1016/j.jsc.2005.09.007).
- Criteria used to skip S-pairs: the product criterion (coprime leading monomials) and the chain
  criterion, B. Buchberger, *A criterion for detecting unnecessary reductions in the construction of
  Gröbner bases*, EUROSAM 1979, LNCS 72, [doi:10.1007/3-540-09519-5_52](https://doi.org/10.1007/3-540-09519-5_52).
  Pairs are taken in the normal selection strategy (smallest lcm first), B. Buchberger, *Gröbner bases:
  an algorithmic method in polynomial ideal theory*, in N. K. Bose (ed.), Multidimensional Systems
  Theory, Reidel (1985).
- Coefficients in K = ℚ(i)(parameters) are handled fraction-free: the S-polynomials and reductions use
  pseudo-division (multiplying by leading coefficients in ℚ[parameters, i], never dividing), the
  polynomials are kept primitive with real leading coefficients, and the polynomial arithmetic is
  FLINT's `fmpq_mpoly` ([flintlib.org](https://flintlib.org)).
- Background (normal forms, standard monomials, finiteness theorem): D. Cox, J. Little, D. O'Shea,
  *Ideals, Varieties, and Algorithms*, Springer, 4th ed. (2015),
  [doi:10.1007/978-3-319-16721-3](https://doi.org/10.1007/978-3-319-16721-3).
"""

EXT_CREDITS = """
- msolve (F4 algorithm, rational coefficients, degrevlex): J. Berthomieu, C. Eder, M. Safey El Din,
  *msolve: a library for solving polynomial systems*, ISSAC 2021,
  [doi:10.1145/3452143.3465545](https://doi.org/10.1145/3452143.3465545), [arXiv:2104.03572](https://arxiv.org/abs/2104.03572);
  F4: J.-C. Faugère, *A new efficient algorithm for computing Gröbner bases (F4)*, J. Pure Appl.
  Algebra 139 (1999) 61–88, [doi:10.1016/S0022-4049(99)00005-5](https://doi.org/10.1016/S0022-4049(99)00005-5).
- Singular (`std` with `option(redSB)`, coefficient field ℚ(parameters)): W. Decker, G.-M. Greuel,
  G. Pfister, H. Schönemann, *Singular — a computer algebra system for polynomial computations*,
  [singular.uni-kl.de](https://www.singular.uni-kl.de).
- An external basis is trusted to generate no more than the relations; WolfSymb interreduces it and
  checks that every relation reduces to zero modulo it.
"""

INV_CREDITS = """
- Inverses: the multiplication-by-f matrix on the standard monomials is solved by fraction-free
  Gauss–Jordan elimination, E. H. Bareiss, *Sylvester's identity and multistep integer-preserving
  Gaussian elimination*, Math. Comp. 22 (1968) 565–578,
  [doi:10.1090/S0025-5718-1968-0226829-0](https://doi.org/10.1090/S0025-5718-1968-0226829-0).
  Every division is exact; the last pivot is the determinant.
- Elimination-type bases (each element c·xᵢ − tail) with numeric leading coefficients reduce by one
  substitution (FLINT `fmpq_mpoly_compose_fmpq_mpoly`).
"""

BRANCH_CREDITS = """
- Newton–Puiseux method: I. Newton (letters to Oldenburg, 1676); V. Puiseux, *Recherches sur les
  fonctions algébriques*, J. Math. Pures Appl. 15 (1850) 365–480; see R. J. Walker, *Algebraic
  Curves*, Princeton (1950), ch. IV. Each correction comes from the lower convex hull (Newton polygon)
  of F(L + δ); once the remaining root is simple, Newton's iteration on truncated series finishes
  quadratically. Quadratic defining polynomials use the explicit root.
- Certified truncation: each generator is replaced by its truncation plus δ·tᴺ with a fresh symbol δ,
  and N is doubled until no requested coefficient depends on δ (ADR-005).
- Zhukovsky variables x(u) + 1/x(u) = u/g in the Quantum Spectral Curve: N. Gromov, *Introduction to
  the spectrum of N = 4 SYM and the quantum spectral curve* (2017),
  [arXiv:1708.03648](https://arxiv.org/abs/1708.03648).
"""

NC_DEF = r"""
An algebra with generators $X_1,\ldots,X_n$ (and indexed families $L_m$) over
$K = \mathbb{Q}(i)(\text{parameters})$ or $\mathbb{F}_p$ is the free algebra modulo the two-sided ideal of
the relations. Elements are finite sums $\sum_w c_w\,w$ of words with coefficients on the left. Each
relation is oriented as a rewrite rule $w \to r$ with $r$ smaller than $w$ in the degree-lexicographic
word order (generators ordered by declaration, then by labels), and the normal form is the irreducible
representative. Ore generators $X$ act on coefficients by $X\,c = \sigma(c)\,X + \delta(c)$ with
$\sigma$ a shift $v \mapsto v + h$ or the identity and $\delta$ zero or $d/dv$.
"""

NC_CREDITS = """
- Word rules are matched with an Aho–Corasick automaton: A. V. Aho, M. J. Corasick, *Efficient string
  matching: an aid to bibliographic search*, Comm. ACM 18 (1975) 333–340,
  [doi:10.1145/360825.360855](https://doi.org/10.1145/360825.360855).
- Uniqueness of normal forms when every critical overlap resolves (the criterion `check_confluence`
  tests): G. M. Bergman, *The diamond lemma for ring theory*, Adv. Math. 29 (1978) 178–218,
  [doi:10.1016/0001-8708(78)90010-5](https://doi.org/10.1016/0001-8708(78)90010-5).
- Completion (`complete=True`): D. E. Knuth, P. B. Bendix, *Simple word problems in universal
  algebras*, in J. Leech (ed.), Computational Problems in Abstract Algebra, Pergamon (1970) 263–297.
  WolfSymb's completion is bounded by a word degree and a number of new rules.
- Ore extensions (shift and derivation generators): O. Ore, *Theory of non-commutative polynomials*,
  Ann. Math. 34 (1933) 480–508, [doi:10.2307/1968173](https://doi.org/10.2307/1968173).
"""

PBW_CREDITS = """
- Poincaré–Birkhoff–Witt theorem (ordered monomials form a basis of the universal enveloping
  algebra): H. Poincaré (1900); G. Birkhoff, *Representability of Lie algebras and Lie groups by
  matrices*, Ann. Math. 38 (1937) 526–532, [doi:10.2307/1968569](https://doi.org/10.2307/1968569);
  E. Witt, *Treue Darstellung Liescher Ringe*, J. Reine Angew. Math. 177 (1937) 152–160,
  [doi:10.1515/crll.1937.177.152](https://doi.org/10.1515/crll.1937.177.152).
"""

MMA_NC = ("Mathematica: products are `NonCommutativeMultiply` (`a ** b`); algebras with relations are "
          "`NonCommutativeAlgebra` with `NonCommutativeGroebnerBasis`, or the NCAlgebra package "
          "(J. W. Helton, M. C. de Oliveira et al., [github.com/NCAlgebra/NC](https://github.com/NCAlgebra/NC)).")

GUIDE = dict(
    name="algebras",
    title="Commutative quotients and noncommutative algebras",
    summary="""
Algebras with relations: commutative quotient rings over ℚ(i)(parameters) with canonical normal
forms, inverses, minimal polynomials and certified series on a chosen branch (Zhukovsky variables),
and noncommutative algebras given by generators and relations, with indexed families (Virasoro modes),
Ore generators (shift and differential operators), confluence checks and bounded Knuth–Bendix completion.
""",
    sections=[
        ("Quotient rings and Zhukovsky variables",
         ["quotient_ring", "QuotientRing", "QuotientRing.reduce", "QuotientRing.is_zero", "QuotientRing.equal",
          "QuotientRing.inverse", "QuotientRing.minimal_polynomial"]),
        ("Gröbner bases and backends", ["QuotientRing.basis", "QuotientRing.dimension", "QuotientRing.standard_monomials"]),
        ("Branches and certified series", ["QuotientRing.branch", "QuotientRing.series"]),
        ("Defining noncommutative algebras",
         ["algebra", "Algebra.gen", "Algebra.parse", "NCElement", "NCElement.terms", "NCElement.to_expr"]),
        ("Built-in families",
         ["weyl_algebra", "lie_algebra", "clifford_algebra", "grassmann_algebra", "q_commuting_algebra",
          "q_oscillator", "shift_algebra", "differential_algebra", "virasoro_algebra"]),
        ("Commutators and confluence", ["commutator", "anticommutator", "Algebra.check_confluence", "Algebra.prove_confluence", "Algebra.rules"]),
    ],
    tutorial="""
```python
from wolfsymb import *
xp, xm, u, g = symbols("xp xm u g")
R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])
R.reduce(xp + 1/xp)                       # (u + 1/2 * I) / g
R.inverse(xp - xm)                        # canonical, by fraction-free elimination
R.series(xp/xm, u, oo, order=3, branches={xp: u/g, xm: u/g})   # certified expansion at u -> oo

W = weyl_algebra()                        # [a, ad] = 1, normal ordering ad before a
W.a**2 * W.ad**2                          # ad^2**a^2 + 4*ad**a + 2
V = virasoro_algebra()
commutator(V.L(2), V.L(-2))               # 4*L(0) + c / 2
S = shift_algebra("u")                    # S*f(u) = f(u + I)*S
S.S * u                                   # (u + I)*S
algebra(["x", "y"], ["x*y = y", "y*x = x"]).check_confluence()["confluent"]   # False
```
""",
)

# ---------------------------------------------------------------- quotient rings

ENTRIES = [
    entry("quotient_ring",
          [("quotient_ring(generators, relations)", "the commutative quotient ring K[generators]/(relations) over K = ℚ(i)(parameters)."),
           ("quotient_ring(generators, relations, order=\"lex\", base=None, backend=\"auto\")",
            "chooses the monomial order, restricts the allowed parameters, or picks the Gröbner engine.")],
          details=[
              "Every symbol in the relations that is not a generator is a parameter, an element of the coefficient field; "
              "dividing by g or by u + I/2 is allowed. An atom that contains a generator (such as `sin(x)`) is rejected.",
              "Relations are expressions equal to zero (or strings, parsed with the generators and `base` as symbols). "
              "They must be polynomial in the generators; parameters may appear in denominators.",
              "`order`: \"lex\" (default; the first generator is the most significant), \"deglex\" or \"degrevlex\".",
              "`base=[a, b, ...]` declares the parameters; a relation using any other symbol raises ValueError.",
              "`backend`: \"buchberger\" (built in), \"msolve\" (rational coefficients, no parameters, degrevlex) or \"singular\" "
              "(parameters allowed, any order, real coefficients). \"auto\" uses the built-in engine below five generators, "
              "else msolve or Singular when the binary is installed and the system qualifies. The engine used is `R.backend`.",
              "Returns a `QuotientRing`. Calling the ring, `R(e)`, is `R.reduce(e)`.",
              "Mathematica: `GroebnerBasis[rels, gens, CoefficientDomain -> RationalFunctions]` for the basis and "
              "`PolynomialReduce[e, basis, gens]` for the remainder (the basis agrees up to factors in K).",
          ],
          definition=QR_DEF,
          setup=QR_SETUP,
          examples={
              "Basic examples": [
                  "# Two Zhukovsky variables x± with x± + 1/x± = (u ± I/2)/g:",
                  "R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])\nR.reduce(xp + 1/xp)",
                  "R.reduce(xp**2)",
                  "Q = quotient_ring([x], [x**2 - 2])\nQ.reduce((1 + x)**5)",
              ],
              "Scope": [
                  "# Relations can be strings:",
                  "quotient_ring(['x'], ['x^2 - 3']).reduce('x^3')",
                  "# A positive-dimensional quotient (the circle):",
                  "C = quotient_ring([x, y], [x**2 + y**2 - 1])\nC.reduce(x**4)",
                  "# Parameters in the relations and in denominators:",
                  "quotient_ring([x, y], [x*y - a, y**2 - 2]).reduce(1/x)",
              ],
              "Options": [
                  "# The basis depends on the monomial order:",
                  "quotient_ring([x, y], [x**2 - y, y**2 - x], order='lex').basis",
                  "quotient_ring([x, y], [x**2 - y, y**2 - x], order='degrevlex').basis",
                  "# base declares the allowed parameters:",
                  "b = symbol('b')\nquotient_ring([x, y], ['x^2 - a', 'y - x*b'], base=[a, b]).basis",
                  "# An external engine (here Singular, if installed):",
                  "quotient_ring([x, y], [x**2 - y, y**2 - x], backend='singular').basis",
              ],
              "Applications": [
                  "# x+ / x- expanded at large u on the physical branch x ~ u/g:",
                  "R.series(xp/xm, u, oo, order=3, branches={xp: u/g, xm: u/g})",
              ],
              "Properties and relations": [
                  "# Normal forms are canonical, so equality is decidable:",
                  "R.reduce(xp**2 - (u + I/2)/g*xp) == R.reduce(-1)",
                  "R.is_zero(g*xp**2 - (u + I/2)*xp + g)",
              ],
              "Possible issues": [
                  "# raises: relations must be polynomial in the generators (clear denominators first)\nquotient_ring([x], [x + 1/x - u/g])",
                  "# raises: msolve needs degrevlex, rational coefficients and no parameters\nquotient_ring([x, y], [x**2 - y, y**2 - x], backend='msolve')",
              ],
          },
          algorithms=GB_CREDITS + EXT_CREDITS,
          related=["QuotientRing", "QuotientRing.reduce", "QuotientRing.basis", "QuotientRing.series", "algebra", "solve_linear"],
          guides=G),

    entry("QuotientRing",
          [("QuotientRing(generators, relations, order=\"lex\", base=None, backend=\"auto\")",
            "a commutative quotient ring over ℚ(i)(parameters); usually built with `quotient_ring`.")],
          details=[
              "Attributes: `gens` (generators), `base`, `backend`, and the read-only properties `basis`, `relations`, "
              "`order`, `trivial` (the relations generate the whole ring) and `dimension`.",
              "Methods: `reduce` (also `R(e)`), `is_zero`, `equal`, `inverse`, `minimal_polynomial`, `standard_monomials`, "
              "`branch`, `series`.",
              "Elements are ordinary expressions; every method takes an expression or a string and returns an expression "
              "(or a series).",
              "A quotient ring can serve as the coefficient ring of a noncommutative algebra: `algebra(..., coefficients=R)`.",
          ],
          definition=QR_DEF,
          setup=QR_SETUP,
          examples={
              "Basic examples": ["R", "R.gens", "R.backend, R.order, R.trivial"],
              "Scope": ["# The zero ring: 1 lies in the ideal",
                        "T = quotient_ring([x, y], [x*y - 1, x])\nT.trivial, T.basis, T.reduce(x + 5)"],
          },
          algorithms=GB_CREDITS,
          related=["quotient_ring", "QuotientRing.reduce", "QuotientRing.basis", "QuotientRing.inverse", "QuotientRing.branch"],
          guides=G),

    entry("QuotientRing.reduce",
          [("R.reduce(e)", "the canonical normal form of e in the quotient ring R (also `R(e)`).")],
          details=[
              "The numerator is reduced modulo the Gröbner basis and placed over a denominator in the parameters only, "
              "which is real, primitive and has a positive leading coefficient. Two elements are equal in R exactly when "
              "their normal forms are identical.",
              "Denominators containing generators are inverted in the ring when the quotient is zero-dimensional "
              "(fraction-free linear algebra on the standard monomials) or the basis is of elimination type "
              "(each element c·xᵢ − tail, the tail free of leading generators). A zero divisor in the denominator raises "
              "`DivisionByZeroError`.",
              "In any other quotient the result is the reduced numerator over the reduced denominator, which is not "
              "canonical; use `is_zero` or `equal` to decide equality there.",
              "Mathematica: `PolynomialReduce[e, GroebnerBasis[rels, gens], gens][[2]]` for polynomial e.",
          ],
          setup=QR_SETUP,
          examples={
              "Basic examples": ["R.reduce(xp + 1/xp)", "R.reduce(xp**3)", "Q(x**3 + x**2)"],
              "Scope": ["# Denominators with generators are inverted:", "Q.reduce(1/(1 + x))",
                        "# Strings use the generator names:", "R.reduce('xp*xm - xm*xp')"],
              "Properties and relations": ["# The result is a canonical expression, so == compares ring elements:",
                                           "Q.reduce((x + 1)**2) == Q.reduce(2*x + 3)"],
              "Possible issues": [
                  "# raises: x^2 - 2 is zero in the ring\nQ.reduce(1/(x**2 - 2))",
                  "# In a positive-dimensional quotient a fraction is not inverted (not canonical):",
                  "C = quotient_ring([x, y], [x**2 + y**2 - 1])\nC.reduce(1/x)",
              ],
          },
          algorithms=GB_CREDITS + INV_CREDITS,
          related=["QuotientRing.is_zero", "QuotientRing.inverse", "QuotientRing.basis", "quotient_ring"],
          guides=G),

    entry("QuotientRing.is_zero",
          [("R.is_zero(e)", "True when e is zero in the quotient ring R.")],
          details=["Decided by the normal form. In quotients that are neither zero-dimensional nor of elimination type, "
                   "a fraction a/b is zero exactly when its numerator a lies in the ideal (b is assumed not to be a zero divisor).",
                   "A trivial ring (1 = 0) answers True for every element."],
          setup=QR_SETUP,
          examples={"Basic examples": ["R.is_zero(g*xp + g/xp - u*xp/xp - I/2)", "Q.is_zero(x**4 - 4)", "Q.is_zero(x - 2)"],
                    "Scope": ["C = quotient_ring([x, y], [x**2 + y**2 - 1])\nC.is_zero(x**4 - (1 - y**2)**2)",
                              "C.is_zero(x/(1 - y) - (1 + y)/x)"]},
          algorithms=GB_CREDITS,
          related=["QuotientRing.equal", "QuotientRing.reduce"], guides=G),

    entry("QuotientRing.equal",
          [("R.equal(a, b)", "True when a and b are equal in the quotient ring R.")],
          details=["Same as `R.is_zero(a - b)`."],
          setup=QR_SETUP,
          examples={"Basic examples": ["R.equal(xp + 1/xp, (u + I/2)/g)", "R.equal(xp, xm)", "Q.equal(1/x, x/2)"]},
          related=["QuotientRing.is_zero", "QuotientRing.reduce"], guides=G),

    entry("QuotientRing.inverse",
          [("R.inverse(e)", "the inverse of e in the quotient ring R, in normal form.")],
          details=["Equivalent to `R.reduce(1/e)`.",
                   "In a zero-dimensional quotient the inverse comes from the matrix of multiplication by e on the standard "
                   "monomials, solved by fraction-free (Bareiss) Gauss–Jordan elimination over ℚ[parameters, i]; the answer is canonical.",
                   "A zero divisor raises `DivisionByZeroError`. In a positive-dimensional quotient that is not of elimination "
                   "type the result is the formal fraction 1/e.",
                   "Mathematica: `PolynomialExtendedGCD` for one generator, or an ansatz on the standard monomials solved with `Solve`."],
          setup=QR_SETUP,
          examples={"Basic examples": ["Q.inverse(1 + x)", "R.inverse(xp)", "R.inverse(xp - xm)"],
                    "Properties and relations": ["R.reduce(R.inverse(xp - xm) * (xp - xm))"],
                    "Possible issues": ["# raises: x - 1 is a zero divisor modulo x^2 - 1\nquotient_ring([x], [x**2 - 1]).inverse(x - 1)"]},
          algorithms=INV_CREDITS,
          related=["QuotientRing.reduce", "QuotientRing.minimal_polynomial", "QuotientRing.standard_monomials"], guides=G),

    entry("QuotientRing.minimal_polynomial",
          [("R.minimal_polynomial(e)", "the minimal polynomial of e over K = ℚ(i)(parameters), in the variable t."),
           ("R.minimal_polynomial(e, t)", "uses the symbol (or name) t, which must not be a generator.")],
          details=["Requires a zero-dimensional quotient. The powers 1, e, e², … are reduced to coordinates on the standard monomials "
                   "until they become linearly dependent; the first dependency is the minimal polynomial.",
                   "Parameter denominators are cleared, so the result is a polynomial in t and the parameters (monic only when "
                   "no parameter denominators occur).",
                   "With numeric coefficients the elimination is exact ℚ(i) arithmetic with an incremental echelon form; with "
                   "parameters it is Gaussian elimination over ℚ(i)(parameters).",
                   "A trivial ring gives 1.",
                   "Mathematica: `MinimalPolynomial[s, t]` for algebraic numbers; for an ideal, eliminate with "
                   "`GroebnerBasis[{t - e, rels...}, {gens..., t}]`."],
          setup=QR_SETUP,
          examples={"Basic examples": ["Q.minimal_polynomial(1 + x)", "R.minimal_polynomial(xp + 1/xp)"],
                    "Scope": ["R.minimal_polynomial(xp*xm, 's')",
                              "quotient_ring([x, y], [x**2 - 2, y**2 - 3]).minimal_polynomial(x + y)"],
                    "Possible issues": ["# raises: the circle is not zero-dimensional\nquotient_ring([x, y], [x**2 + y**2 - 1]).minimal_polynomial(x)"]},
          algorithms=GB_CREDITS,
          related=["QuotientRing.dimension", "QuotientRing.inverse", "QuotientRing.branch"], guides=G),

    entry("QuotientRing.basis",
          [("R.basis", "the reduced Gröbner basis of the ideal over K = ℚ(i)(parameters)."),
           ("R.relations", "the relations as given (after parsing).")],
          details=["Basis elements are primitive polynomials in the generators and parameters with real leading coefficients, "
                   "leading terms first; they agree with Mathematica's `GroebnerBasis[rels, gens, CoefficientDomain -> RationalFunctions]` "
                   "up to factors in K.",
                   "Built-in engine: fraction-free Buchberger with the product and chain criteria and the normal selection strategy. "
                   "It is meant for triangular and small systems; large bases go to msolve or Singular (`backend=`).",
                   "`R.order` is the monomial order and `R.backend` the engine used."],
          setup=QR_SETUP,
          examples={"Basic examples": ["R.basis", "quotient_ring([x, y], [x**2 + y**2 - 1, x - y]).basis"],
                    "Scope": ["# Gaussian coefficients: leading coefficients are made real",
                              "quotient_ring([x], [(1 + I)*x**2 + 1]).basis"],
                    "Options": ["quotient_ring([x, y], [x**2 + y**2 - 1, x - y], order='degrevlex').basis",
                                "# Five or more generators go to msolve (degrevlex, numeric) or Singular when installed:",
                                "z = symbols('z1 z2 z3 z4 z5')\nP = quotient_ring(z, [zi**2 - 2 for zi in z], order='degrevlex')\nP.backend, P.dimension"],
                    "Properties and relations": ["# The relations reduce to zero modulo the basis:",
                                                 "[R.is_zero(r) for r in R.relations]"]},
          algorithms=GB_CREDITS + EXT_CREDITS,
          related=["quotient_ring", "QuotientRing.dimension", "QuotientRing.standard_monomials"], guides=G),

    entry("QuotientRing.dimension",
          [("R.dimension", "the dimension of R as a vector space over K = ℚ(i)(parameters), or None when it is infinite.")],
          details=["A property, read from the leading monomials of the basis: the number of standard monomials when finitely many "
                   "exist (a zero-dimensional ideal, finitely many solutions counted with multiplicity).",
                   "The zero ring has dimension 0."],
          setup=QR_SETUP,
          examples={"Basic examples": ["R.dimension", "Q.dimension", "quotient_ring([x, y], [x**2 + y**2 - 1]).dimension"],
                    "Scope": ["quotient_ring([x, y], [x*y - 1, x]).dimension"]},
          algorithms=GB_CREDITS,
          related=["QuotientRing.standard_monomials", "QuotientRing.basis"], guides=G),

    entry("QuotientRing.standard_monomials",
          [("R.standard_monomials()", "the monomials not divisible by any leading monomial of the basis: a K-basis of R.")],
          details=["Raises when the quotient is not zero-dimensional (infinitely many standard monomials).",
                   "Normal forms (`reduce`) are K-linear combinations of these monomials."],
          setup=QR_SETUP,
          examples={"Basic examples": ["R.standard_monomials()", "quotient_ring([x, y], [x**2 - y, y**2 - x]).standard_monomials()"],
                    "Possible issues": ["# raises: infinitely many standard monomials\nquotient_ring([x, y], [x**2 + y**2 - 1]).standard_monomials()"]},
          algorithms=GB_CREDITS,
          related=["QuotientRing.dimension", "QuotientRing.reduce"], guides=G),

    entry("QuotientRing.branch",
          [("R.branch(gen, var, point=oo, leading=L, order=6)",
            "the root of gen's defining polynomial whose expansion starts with L, as a series in the parameter var at point.")],
          details=["The defining polynomial is a basis element in gen alone, else gen's minimal polynomial.",
                   "`leading` is required: the leading behaviour of the wanted root, for example `u/g` for the physical branch of a "
                   "Zhukovsky variable at u → ∞, or `g/u` for the other one.",
                   "Quadratics use the explicit root that matches. Other degrees use Newton–Puiseux steps (fractional exponents are "
                   "allowed), then Newton's iteration once the remaining root is simple.",
                   "When several roots continue the given leading term (a multiple root that splits), the error asks for more "
                   "leading terms, for example `leading=t + t**Fraction(3, 2)`.",
                   "`var` must be a parameter, not a generator. `order` is the last exponent kept."],
          setup=QR_SETUP + "Z = quotient_ring([x], [g*x**2 - u*x + g])\n",
          examples={"Basic examples": ["Z = quotient_ring([x], [g*x**2 - u*x + g])\nZ.branch(x, u, oo, leading=u/g, order=4)",
                                       "Z.branch(x, u, oo, leading=g/u, order=4)",
                                       "R.branch(xp, u, oo, leading=u/g, order=3)"],
                    "Scope": ["# A cubic: three roots near t = 0",
                              "K = quotient_ring([y], [y**3 - y - t])\nK.branch(y, t, 0, leading=1, order=4)",
                              "K.branch(y, t, 0, leading=-t, order=4)",
                              "# Puiseux exponents:",
                              "P = quotient_ring([y], [y**3 - t*y - t**2])\nP.branch(y, t, 0, leading=t**Fraction(1, 2), order=2)",
                              "# Small coupling instead of large u:",
                              "Z.branch(x, g, 0, leading=u/g, order=3)"],
                    "Possible issues": [
                        "# raises: (y - t)^2 = t^3 has two roots starting with t\nquotient_ring([y], [(y - t)**2 - t**3]).branch(y, t, 0, leading=t, order=3)",
                        "# More leading terms select one:",
                        "quotient_ring([y], [(y - t)**2 - t**3]).branch(y, t, 0, leading=t + t**Fraction(3, 2), order=3)",
                        "# raises: t is not the start of a root of y^3 = t\nquotient_ring([y], [y**3 - t]).branch(y, t, 0, leading=t, order=2)"]},
          algorithms=BRANCH_CREDITS,
          related=["QuotientRing.series", "QuotientRing.minimal_polynomial", "series"], guides=G),

    entry("QuotientRing.series",
          [("R.series(e, var, point=oo, order=6, branches={gen: leading, ...})",
            "the series of the ring element e in var with each listed generator replaced by its chosen branch.")],
          details=["e is first put in normal form; each generator in `branches` is replaced by `R.branch(gen, var, point, leading=…)`.",
                   "The precision is certified: each branch becomes its truncation plus δ·tᴺ with a fresh symbol δ, and N is "
                   "increased until no requested coefficient depends on δ. Cancellations between branches therefore never give "
                   "wrong coefficients; if they are too deep, the call raises instead.",
                   "Returns a series object (see `series`)."],
          setup=QR_SETUP + "Z = quotient_ring([x], [g*x**2 - u*x + g])\n",
          examples={"Basic examples": ["R.series(xp/xm, u, oo, order=3, branches={xp: u/g, xm: u/g})",
                                       "Z.series(x**2 + 1/x**2, u, oo, order=2, branches={x: u/g})"],
                    "Scope": ["# The leading terms cancel; the coefficients shown are still exact:",
                              "R.series(xp - xm, u, oo, order=3, branches={xp: u/g, xm: u/g})",
                              "# Mixed branches:",
                              "R.series(xp*xm, u, oo, order=2, branches={xp: u/g, xm: g/u})"],
                    "Properties and relations": ["# x + 1/x = u/g holds on the branch to all orders:",
                                                 "Z.series(x + 1/x, u, oo, order=4, branches={x: u/g})"]},
          algorithms=BRANCH_CREDITS,
          related=["QuotientRing.branch", "series", "series_weighted"], guides=G),
]

# ---------------------------------------------------------------- noncommutative algebras

ENTRIES += [
    entry("algebra",
          [("algebra(generators, relations)", "a noncommutative algebra given by generators and relations; elements multiply with `*`."),
           ("algebra(generators, relations, ore={...}, coefficients=R, characteristic=p)",
            "adds Ore generators acting on coefficients, coefficients in a quotient ring, or works over 𝔽_p."),
           ("algebra(generators, relations, complete=True, max_degree=6, label_range=3, max_new_rules=50)",
            "runs a bounded Knuth–Bendix completion."),
           ("Algebra(generators, relations=(), ...)", "the class of the result (same arguments); the built-in families also return an `Algebra`.")],
          details=[
              "This page also documents the class `Algebra` (a separate page would collide with this one on case-insensitive file systems).",
              "`generators` lists names in order; earlier generators come first in normal-ordered words. An indexed family is "
              "written `\"L(m)\"` (one integer label) or `\"J(a, m)\"` (two); family members are ordered by labels ascending.",
              "Exchange relations: `\"comm(X, Y) = R\"`, `\"anticomm(X, Y) = R\"` and `\"X*Y = q*Y*X + R\"`, also with pattern "
              "labels, `\"comm(L(m), L(n)) = (m - n)*L(m + n) + c/12*(m^3 - m)*delta(m + n)\"`, where `delta(k)` is 1 for k = 0 "
              "and 0 otherwise. An out-of-order pair X > Y rewrites to q·Y X + R; an equal pair with q ≠ 1 rewrites to R/(1 − q), "
              "so `anticomm(g, g) = 2` gives g g → 1.",
              "Any other `\"lhs = rhs\"` or `\"expr\"` (= 0) on concrete generators becomes a word rule, oriented by its leading word "
              "(degree-lexicographic) and made monic.",
              "In relation text `*` is the ordered product. With `dialect=\"mathematica\"` (or the Mathematica syntax active) write "
              "`a**b` and `==`.",
              "`ore={\"S\": (\"u\", I)}` makes S a shift, S·f(u) = f(u + I)·S; `ore={\"D\": (\"x\", \"derivation\")}` gives "
              "D·f(x) = f(x)·D + f′(x). Ore generators need characteristic 0.",
              "`coefficients=R` reduces coefficients in the quotient ring R (for example Zhukovsky variables as coefficients of "
              "shift operators). A generator whose relations involve the Ore variable is an algebraic function of it: an Ore "
              "operator cannot move past it (UnsupportedDomainError), while coefficients that reduce to expressions without "
              "such generators (y + 1/y = u/g) shift normally.",
              "Coefficients sit on the left: exact numbers in ℚ(i) (or 𝔽_p) or canonical rational functions of parameters "
              "(normalised with `together`).",
              "`complete=True` stores the completion report in `A.completion`.",
              "The result `A`: unlabelled generators are attributes (`A.x`) and a family is a function of its labels (`A.L(-2)`); "
              "`A.gens` lists the unlabelled generators and `A.families` all of them as (name, number of labels). Calling the "
              "algebra converts: `A(\"x*y\")` parses text, `A(expr)` reads a sum of `coefficient * ncmul(...)`, `A(2)` is a scalar; "
              "`A.one()`, `A.zero()`. Other members: `gen`, `parse`, `check_confluence`, `rules`, `characteristic`, `completion`.",
              "Elements of different algebras cannot be combined, even when the algebras are built identically.",
              MMA_NC,
          ],
          definition=NC_DEF,
          setup="u, x, g = symbols('u x g')\n",
          examples={
              "Basic examples": ["A = algebra(['x', 'y'], ['comm(y, x) = x'])\nA.y * A.x",
                                 "A.y**2 * A.x",
                                 "# An indexed family with a pattern relation (affine u(1) currents):",
                                 "KM = algebra(['J(a, m)'], ['comm(J(a, m), J(b, n)) = k*m*delta(a - b)*delta(m + n)'])\nKM.J(1, 1) * KM.J(1, -1)"],
              "Scope": ["# Word rules on concrete generators:",
                        "B = algebra(['a', 'b'], ['a*a = b', 'b*a = a*b'])\nB.a**3",
                        "# A relation written as an expression equal to zero:",
                        "(lambda A: A.y * A.x)(algebra(['x', 'y'], ['x*y - y*x - 1']))",
                        "# The algebra object:",
                        "KM.families, B.gens, B('a*b*a')"],
              "Options": ["# Ore generators: a shift and a derivation",
                          "O = algebra(['D', 'S'], ore={'D': ('x', 'derivation'), 'S': ('u', 1)})\nO.D * x * u",
                          "O.S * x * u",
                          "# Coefficients in a quotient ring (Zhukovsky variable):",
                          "Z = quotient_ring([symbol('y')], [g*symbol('y')**2 - u*symbol('y') + g])\nA = algebra(['S'], ore={'S': (u, I)}, coefficients=Z)\nA.S * (symbol('y') + 1/symbol('y'))",
                          "# Characteristic 3: the binomial coefficients vanish",
                          "W3 = algebra(['ad', 'a'], ['comm(a, ad) = 1'], characteristic=3)\nW3.a**3 * W3.ad**3",
                          "# Mathematica dialect:",
                          "M = algebra(['x', 'y'], ['y**x == x**y + 1'], dialect='mathematica')\nM.y * M.x",
                          "# Bounded Knuth-Bendix completion adds the missing rules:",
                          "C = algebra(['x', 'y'], ['x*y = y', 'y*x = x'], complete=True)\nC.completion['added']"],
              "Possible issues": ["# raises: two separately built algebras are different\nweyl_algebra().a * weyl_algebra().ad",
                                  "# raises: y depends on u through its relation, so S cannot move past it\nA.S * symbol('y')",
                                  "# raises: Ore generators need characteristic 0\nalgebra(['D'], ore={'D': ('x', 'derivation')}, characteristic=5)",
                                  "# raises: in the Mathematica dialect = is assignment; use ==\nalgebra(['x', 'y'], ['y**x = x**y + 1'], dialect='mathematica')"],
          },
          algorithms=NC_CREDITS,
          related=["NCElement", "Algebra.gen", "Algebra.check_confluence", "commutator", "weyl_algebra", "shift_algebra", "quotient_ring"],
          guides=G),

    entry("Algebra.gen",
          [("A.gen(name)", "the generator called name."),
           ("A.gen(name, l1, l2, ...)", "the member of an indexed family with integer labels l1, l2, ….")],
          details=["`A.gen(\"L\", -2)` is the same as `A.L(-2)`; members are created on first use."],
          examples={"Basic examples": ["V = virasoro_algebra()\nV.gen('L', -2)", "V.gen('L', 2) * V.gen('L', -2)",
                                       "Wm = weyl_algebra(modes=True)\nWm.gen('a', 1) * Wm.gen('ad', 1)"]},
          related=["algebra"], guides=G),

    entry("Algebra.parse",
          [("A.parse(text)", "the element written in text, in normal form (also `A(text)`)."),
           ("A.parse(text, dialect=\"mathematica\")", "reads Mathematica input, with `**` for the ordered product.")],
          details=["In FacetIR text `*` between generators is the ordered product and `^` a power; parameters are coefficients.",
                   "The default dialect follows the active syntax (`set_syntax`)."],
          examples={"Basic examples": ["W = weyl_algebra()\nW.parse('a^2*ad')", "W.parse('a**ad - ad**a', dialect='mathematica')",
                                       "W('h*a*ad')"]},
          related=["algebra", "NCElement.to_expr", "parse"], guides=G),

    entry("NCElement",
          [("NCElement", "an element of a noncommutative algebra: a sum of coefficient × word, always in normal form.")],
          details=["Arithmetic: `+`, `-`, `*` (noncommutative), `/` by a scalar, `**` by a nonnegative integer; Python scalars and "
                   "expressions are coefficients. `^` raises TypeError (it is not a power in Python).",
                   "`==` compares normal forms, so it decides equality in the algebra when the rewriting system is confluent "
                   "(see `Algebra.check_confluence`).",
                   "Printed with `**` for the ordered product and `^` for powers of one generator; `to_text(\"mathematica\")` "
                   "gives Mathematica input, `to_expr()` a WolfSymb expression with `ncmul`.",
                   "Other members: `terms()`, `is_zero()`, `len(e)` (number of terms), `commutator(b)`, `algebra`."],
          definition=NC_DEF,
          setup="W = weyl_algebra()\na, ad = W.a, W.ad\n",
          examples={"Basic examples": ["a * ad", "(a * ad)**2", "(a * ad) / 2 - ad * a"],
                    "Properties and relations": ["a * ad - ad * a == 1", "len(a**2 * ad**2)", "(a * ad - ad * a - 1).is_zero()"],
                    "Possible issues": ["# raises: use ** for powers\na ^ 2"]},
          algorithms=NC_CREDITS,
          related=["algebra", "NCElement.terms", "NCElement.to_expr", "commutator"], guides=G),

    entry("NCElement.terms",
          [("e.terms()", "the terms of e as a list of (word as a list of generators, coefficient), largest word first.")],
          details=["Each word is the list of generator names of a normal-ordered monomial (the order fixed by the "
                   "algebra's rewriting rules); the empty word is the scalar part.",
                   "Coefficients are expressions in the algebra's parameters, so `terms()` is the way to read a result "
                   "without parsing its printed form."],
          setup="W = weyl_algebra()\na, ad = W.a, W.ad\n",
          examples={"Basic examples": ["(a**2 * ad**2).terms()", "(symbol('h') * a * ad).terms()"]},
          related=["NCElement", "NCElement.to_expr", "Algebra.rules"], guides=G),

    entry("NCElement.to_expr",
          [("e.to_expr()", "e as an expression: a sum of coefficient * ncmul(generators...)."),
           ("e.to_text(dialect=\"surface\")", "e as text in FacetIR (`\"surface\"`) or Mathematica (`\"mathematica\"`) syntax.")],
          details=["`ncmul` is the reserved noncommutative product head (Mathematica `NonCommutativeMultiply`); its L0 rules only "
                   "flatten and move numbers out. `A(expr)` reads such an expression back.",
                   "A commutative product of two generators in the input is ambiguous and is rejected."],
          setup="W = weyl_algebra()\na, ad = W.a, W.ad\n",
          examples={"Basic examples": ["(a * ad).to_expr()", "to_mathematica((a**2 * ad).to_expr())", "(a * ad).to_text('mathematica')"],
                    "Properties and relations": ["W((a**2 * ad).to_expr()) == a**2 * ad"],
                    "Possible issues": ["# raises: a*ad as a commutative product is ambiguous\nW(symbol('a') * symbol('ad'))",
                                        "W(parse('ncmul(a, ad)'))"]},
          related=["NCElement", "Algebra.parse", "to_mathematica"], guides=G),

    entry("commutator",
          [("commutator(a, b)", "the commutator a·b − b·a of two algebra elements, in normal form."),
           ("a.commutator(b)", "the same, as a method.")],
          details=["Mathematica (with NCAlgebra or `NonCommutativeMultiply`): `a ** b - b ** a`."],
          setup="W = weyl_algebra()\na, ad = W.a, W.ad\n",
          examples={"Basic examples": ["commutator(a, ad)", "commutator(a, ad**3)", "a.commutator(ad**2 * a)"],
                    "Scope": ["V = virasoro_algebra()\ncommutator(V.L(3), V.L(-3))",
                              "D = differential_algebra('x')\ncommutator(D.D, symbol('x') * D.D)"],
                    "Applications": ["# The sl(2) Casimir is central:",
                                     "s = lie_algebra(['e', 'f', 'h'], {('e', 'f'): 'h', ('h', 'e'): '2*e', ('h', 'f'): '-2*f'})\nCas = s.e*s.f + s.f*s.e + s.h*s.h/2\n[commutator(Cas, X) for X in (s.e, s.f, s.h)]"],
                    "Properties and relations": ["# Jacobi identity:",
                                                 "commutator(a, commutator(ad, a*ad)) + commutator(ad, commutator(a*ad, a)) + commutator(a*ad, commutator(a, ad))"]},
          related=["anticommutator", "NCElement", "lie_algebra"], guides=G),

    entry("anticommutator",
          [("anticommutator(a, b)", "the anticommutator a·b + b·a of two algebra elements, in normal form.")],
          details=["Both arguments must belong to the same algebra; the result is reduced by its rewriting rules like "
                   "any product.",
                   "Script name `anticomm` (on algebra elements); `commutator` gives a·b − b·a."],
          setup="W = weyl_algebra()\na, ad = W.a, W.ad\n",
          examples={"Basic examples": ["anticommutator(a, ad)",
                                       "Cl = clifford_algebra([[1, 0], [0, -1]])\nanticommutator(Cl.g0, Cl.g1)",
                                       "anticommutator(Cl.g1, Cl.g1)"]},
          related=["commutator", "clifford_algebra", "grassmann_algebra"], guides=G),

    entry("Algebra.prove_confluence",
          [("A.prove_confluence()", "a proof of confluence for all labels of the indexed families: {proved, method, reason}.")],
          details=["Lie-type algebras: every pair of families has one bracket template [X, Y] = X Y − s Y X (s = ±1) with plain label "
                   "variables and a right-hand side linear in the generators plus scalars; no word rules, no Ore generators, "
                   "characteristic 0. The templates define a Lie superalgebra (odd families are those with s = −1 among "
                   "themselves), and the normal forms are its PBW monomials exactly when the brackets are graded antisymmetric and "
                   "satisfy the graded Jacobi identity (Bergman's diamond lemma).",
                   "Both conditions are checked with symbolic labels. Coefficients are polynomials times products of delta(linear "
                   "form); each polynomial must vanish on the subspace where its deltas fire (solved for the labels and expanded). "
                   "The condition is sufficient, so `proved` is never wrong; `reason` says what was not established.",
                   "Skew relations X Y = λ Y X with no further terms (q-commuting variables) are confluent outright.",
                   "Other algebras (word rules, general λ with extra terms, quadratic right-hand sides) report `proved: False` with "
                   "the reason; `check_confluence` remains the test for them."],
          examples={"Basic examples": ["virasoro_algebra().prove_confluence()",
                                       "algebra(['psi(i)'], ['anticomm(psi(i), psi(j)) = delta(i - j)']).prove_confluence()"],
                    "Possible issues": ["# A central term that is not antisymmetric is refused:",
                                        "algebra(['L(m)'], ['comm(L(m), L(n)) = (m - n)*L(m + n) + c*m^2*delta(m + n)']).prove_confluence()"]},
          algorithms="- G. M. Bergman, *The diamond lemma for ring theory*, Adv. Math. 29 (1978) 178–218. Poincaré–Birkhoff–Witt for Lie "
                     "superalgebras: V. G. Kac, *Lie superalgebras*, Adv. Math. 26 (1977) 8–96.",
          related=["Algebra.check_confluence", "virasoro_algebra", "lie_algebra"], guides=G),

    entry("Algebra.check_confluence",
          [("A.check_confluence(max_degree=6, label_range=3)",
            "reduces every critical overlap two ways and reports whether normal forms are unique: {confluent, checked, failures, complete, added, proved, proof}.")],
          details=["Critical words: overlaps and inclusions of word rules up to `max_degree` letters, and, for exchange relations, "
                   "triples X Y Z of generators where both X Y and Y Z rewrite, with family labels in [−label_range, label_range].",
                   "For algebras with Ore generators it also checks that each rule is compatible with their action, comparing "
                   "lhs·c and rhs·c for test coefficients c = v, v², 1/(v + 1).",
                   "`failures` lists the word and its two different normal forms (at most 20); `complete` is False when a critical word "
                   "exceeded `max_degree`.",
                   "By Bergman's diamond lemma, resolving all critical overlaps proves uniqueness for finitely many word rules. For "
                   "indexed families the check is bounded by the label window, so it is a test; `proved` is then True only when "
                   "`prove_confluence()` establishes confluence for all labels. `proof` names the argument: \"all critical "
                   "overlaps (finitely many generators)\", \"graded Jacobi identity\" or \"skew relations\".",
                   "For a Lie algebra, failure of confluence on a triple means the brackets violate the Jacobi identity.",
                   "To add the missing rules, build the algebra with `complete=True` (bounded Knuth–Bendix completion)."],
          examples={"Basic examples": ["virasoro_algebra().check_confluence()",
                                       "A = algebra(['x', 'y'], ['x*y = y', 'y*x = x'])\nA.check_confluence()['failures']"],
                    "Options": ["virasoro_algebra().check_confluence(label_range=2)['checked']"],
                    "Applications": ["# Brackets that violate the Jacobi identity are detected:",
                                     "bad = lie_algebra(['x', 'y', 'z'], {('x', 'y'): 'z', ('y', 'z'): 'z', ('z', 'x'): 'y'})\nbad.check_confluence()['confluent']",
                                     "lie_algebra(['x', 'y', 'z'], {('x', 'y'): 'z', ('y', 'z'): 'x', ('z', 'x'): 'y'}).check_confluence()['confluent']",
                                     "# A relation incompatible with the shift S u = (u + I) S:",
                                     "algebra(['S'], ['S*S = 1'], ore={'S': ('u', I)}).check_confluence()['failures']"],
                    "Properties and relations": ["# Completion makes the system confluent:",
                                                 "C = algebra(['x', 'y'], ['x*y = y', 'y*x = x'], complete=True)\nC.rules",
                                                 "C.check_confluence()['confluent']"]},
          algorithms=NC_CREDITS,
          related=["algebra", "Algebra.rules", "lie_algebra"], guides=G),

    entry("Algebra.rules",
          [("A.rules", "the word rules as (left-hand word as a list of generators, right-hand side).")],
          details=["Exchange relations (commutators, anticommutators, `X*Y = q*Y*X + R`, family templates) are instantiated on demand "
                   "and do not appear here; only rules on concrete words do, including those added by completion."],
          examples={"Basic examples": ["algebra(['x', 'y'], ['x*y*x = y', 'y*y = 1']).rules",
                                       "weyl_algebra().rules"],
                    "Scope": ["algebra(['x', 'y'], ['x*y = y', 'y*x = x'], complete=True).rules"]},
          algorithms=NC_CREDITS,
          related=["Algebra.check_confluence", "NCElement.terms"], guides=G),
]

# ---------------------------------------------------------------- built-in families

ENTRIES += [
    entry("weyl_algebra",
          [("weyl_algebra()", "the oscillator (Weyl) algebra with [a, ad] = 1; normal ordering puts ad before a."),
           ("weyl_algebra(modes=True, hbar=1, names=(\"ad\", \"a\"))",
            "uses mode families ad(i), a(i) with [a(i), ad(j)] = hbar·δ_ij, a symbolic ħ, or other names.")],
          details=["The generators are declared (creation, annihilation), so normal-ordered words are ad^m a^n (Wick normal order).",
                   "The Weyl algebra in operator form is `differential_algebra` (D·x = x·D + 1)."],
          definition=r"$[a, a^\dagger] = \hbar$; with modes $[a_i, a_j^\dagger] = \hbar\,\delta_{ij}$, $[a_i, a_j] = [a_i^\dagger, a_j^\dagger] = 0$.",
          examples={"Basic examples": ["W = weyl_algebra()\nW.a * W.ad", "W.a**2 * W.ad**2", "commutator(W.a, W.ad**3)"],
                    "Options": ["Wh = weyl_algebra(hbar=symbol('h'))\nWh.a * Wh.ad",
                                "Wm = weyl_algebra(modes=True)\nWm.a(1) * Wm.ad(1), Wm.a(1) * Wm.ad(2)",
                                "X = weyl_algebra(names=('x', 'p'), hbar=I)\nX.p * X.x"],
                    "Applications": ["# The number operator N = ad a counts quanta: [N, ad^k] = k ad^k",
                                     "N = W.ad * W.a\ncommutator(N, W.ad**3)"]},
          algorithms=NC_CREDITS,
          related=["differential_algebra", "q_oscillator", "algebra", "commutator"], guides=G),

    entry("lie_algebra",
          [("lie_algebra(generators, brackets)", "the universal enveloping algebra of a Lie algebra, with PBW normal ordering.")],
          details=["`brackets` maps pairs of generator names to the bracket [x, y] as text or an expression; pairs not given commute.",
                   "Normal-ordered words are ordered monomials in the declared order of the generators, which form a basis by the "
                   "Poincaré–Birkhoff–Witt theorem when the brackets satisfy the Jacobi identity. `check_confluence` detects brackets "
                   "that do not."],
          definition=r"$U(\mathfrak g) = T(\mathfrak g)/(x\otimes y - y\otimes x - [x,y])$; basis $x_1^{k_1}\cdots x_n^{k_n}$.",
          setup="s = lie_algebra(['e', 'f', 'h'], {('e', 'f'): 'h', ('h', 'e'): '2*e', ('h', 'f'): '-2*f'})\n",
          examples={"Basic examples": ["s = lie_algebra(['e', 'f', 'h'], {('e', 'f'): 'h', ('h', 'e'): '2*e', ('h', 'f'): '-2*f'})\ns.h * s.e",
                                       "s.f * s.e * s.h"],
                    "Applications": ["Cas = s.e*s.f + s.f*s.e + s.h*s.h/2\ncommutator(Cas, s.e)",
                                     "# so(3): [x, y] = z and cyclic",
                                     "so3 = lie_algebra(['x', 'y', 'z'], {('x', 'y'): 'z', ('y', 'z'): 'x', ('z', 'x'): 'y'})\nso3.z * so3.y * so3.x"],
                    "Possible issues": ["# Brackets violating Jacobi give a non-confluent system:",
                                        "lie_algebra(['x', 'y', 'z'], {('x', 'y'): 'z', ('y', 'z'): 'z', ('z', 'x'): 'y'}).check_confluence()['confluent']"]},
          algorithms=PBW_CREDITS + NC_CREDITS,
          related=["commutator", "Algebra.check_confluence", "algebra", "virasoro_algebra"], guides=G),

    entry("clifford_algebra",
          [("clifford_algebra(metric, name=\"g\")", "the Clifford algebra {g_i, g_j} = 2·metric[i][j] on generators g0, g1, ….")],
          details=["`metric` is a symmetric matrix (nested lists of numbers, expressions or strings); only the upper triangle is read.",
                   "Normal-ordered words are products g_{i1} g_{i2} … with increasing indices."],
          definition=r"$\gamma_i\gamma_j + \gamma_j\gamma_i = 2\,\eta_{ij}$.",
          examples={"Basic examples": ["Cl = clifford_algebra([[1, 0], [0, -1]])\nCl.g1 * Cl.g0", "Cl.g1 * Cl.g1", "(Cl.g0 * Cl.g1)**2"],
                    "Applications": ["# Dirac matrices in 4d, mostly-minus metric; gamma5 = I g0 g1 g2 g3 squares to 1",
                                     "D4 = clifford_algebra([[1,0,0,0],[0,-1,0,0],[0,0,-1,0],[0,0,0,-1]])\ng5 = I * D4.g0 * D4.g1 * D4.g2 * D4.g3\ng5 * g5",
                                     "anticommutator(g5, D4.g2)"],
                    "Scope": ["# A symbolic metric",
                              "S = clifford_algebra([['m', 0], [0, 'm']])\nS.g0 * S.g0"]},
          algorithms=NC_CREDITS,
          related=["grassmann_algebra", "anticommutator", "algebra"], guides=G),

    entry("grassmann_algebra",
          [("grassmann_algebra(names)", "the exterior (Grassmann) algebra on anticommuting generators: θ_i θ_j = −θ_j θ_i, θ_i² = 0.")],
          details=["`names` is a list or a space-separated string."],
          examples={"Basic examples": ["Gr = grassmann_algebra('t1 t2 t3')\nGr.t2 * Gr.t1", "Gr.t1 * Gr.t1", "Gr.t3 * Gr.t2 * Gr.t1"],
                    "Properties and relations": ["(Gr.t1 + Gr.t2)**2", "# The Clifford algebra of the zero metric is the Grassmann algebra:", "(lambda C: C.g1 * C.g0 + C.g0 * C.g1)(clifford_algebra([[0, 0], [0, 0]]))"]},
          related=["clifford_algebra", "anticommutator"], guides=G),

    entry("q_commuting_algebra",
          [("q_commuting_algebra(names, q=\"q\")", "generators with x_i x_j = q x_j x_i for i < j (the quantum plane for two generators).")],
          details=["Normal order keeps the declared order, so x_j x_i (i < j) rewrites to q⁻¹ x_i x_j."],
          definition=r"$x_i x_j = q\,x_j x_i$ for $i < j$.",
          examples={"Basic examples": ["P = q_commuting_algebra('x y')\nP.y * P.x", "(P.x + P.y)**2"],
                    "Options": ["(lambda A: A.y * A.x)(q_commuting_algebra('x y', q=-1))"]},
          related=["q_oscillator", "grassmann_algebra"], guides=G),

    entry("q_oscillator",
          [("q_oscillator(q=\"q\", names=(\"ad\", \"a\"))", "the q-deformed oscillator a·ad − q·ad·a = 1.")],
          details=["This is the Arik–Coon form; q = 1 gives the Weyl algebra."],
          definition=r"$a a^\dagger - q\,a^\dagger a = 1$.",
          algorithms="M. Arik, D. D. Coon, *Hilbert spaces of analytic functions and generalized coherent states*, J. Math. Phys. 17 (1976) 524.",
          examples={"Basic examples": ["O = q_oscillator()\nO.a * O.ad", "O.a * O.ad**2"],
                    "Properties and relations": ["(lambda O: O.a * O.ad**2)(q_oscillator(q=1))", "(lambda W: W.a * W.ad**2)(weyl_algebra())"]},
          related=["weyl_algebra", "q_commuting_algebra"], guides=G),

    entry("shift_algebra",
          [("shift_algebra(var=\"u\")", "shift operators S·f(u) = f(u + I)·S with the inverse Si (S·Si = Si·S = 1)."),
           ("shift_algebra(var, step=h, inverse=True, name=\"S\")", "uses the step h, drops the inverse, or renames S (the inverse is name + \"i\").")],
          details=["S and Si are Ore generators: coefficients are rational functions of `var` (and parameters), moved to the left with "
                   "the shift. This is the setting of Baxter and QSC finite-difference equations, where f^± = f(u ± i/2) and "
                   "f^[±2] = f(u ± i).",
                   "To use Zhukovsky variables as coefficients, build the operators with `algebra(..., ore=..., coefficients=R)`."],
          definition=r"$S\,f(u) = f(u + h)\,S$, $S^{-1} f(u) = f(u - h)\,S^{-1}$, default $h = i$.",
          setup="u = symbol('u')\n",
          examples={"Basic examples": ["S = shift_algebra('u')\nS.S * u", "S.Si * u**2", "S.S**2 * u"],
                    "Scope": ["S.S * (1/u)", "# A Baxter-type operator acting on u:",
                              "(S.S + S.Si - 2) * u**2"],
                    "Options": ["(lambda A: A.S * u)(shift_algebra('u', step=1))",
                                "T = shift_algebra('x', step=1, inverse=False, name='T')\nT.T * symbol('x')"],
                    "Properties and relations": ["S.S * S.Si", "S.check_confluence()['confluent']"]},
          algorithms=NC_CREDITS,
          related=["differential_algebra", "algebra", "quotient_ring"], guides=G),

    entry("differential_algebra",
          [("differential_algebra(var=\"x\", name=\"D\")", "differential operators with D·f(x) = f(x)·D + f′(x).")],
          details=["D is an Ore derivation, so any coefficient that `diff` can differentiate is allowed (rational functions, sin, exp, …).",
                   "With polynomial coefficients this is the Weyl algebra in operator form."],
          definition=r"$D\,f(x) = f(x)\,D + f'(x)$.",
          setup="x = symbol('x')\n",
          examples={"Basic examples": ["D = differential_algebra('x')\nD.D * x", "D.D**2 * x**2", "D.D * sin(x)"],
                    "Applications": ["# Euler operator x D: [D, x D] = D",
                                     "commutator(D.D, x * D.D)"]},
          algorithms=NC_CREDITS,
          related=["shift_algebra", "weyl_algebra", "diff"], guides=G),

    entry("virasoro_algebra",
          [("virasoro_algebra(c=\"c\", name=\"L\")", "the Virasoro algebra [L(m), L(n)] = (m − n) L(m + n) + c/12 (m³ − m) δ_{m+n,0}.")],
          details=["L is an indexed family with one integer label; the commutator is an exchange template instantiated on first use "
                   "and cached per pair. Normal order: increasing labels.",
                   "`check_confluence` checks the Jacobi identity on the label window [−label_range, label_range]."],
          definition=r"$[L_m, L_n] = (m-n)\,L_{m+n} + \frac{c}{12}\,(m^3 - m)\,\delta_{m+n,0}$.",
          algorithms="M. A. Virasoro, *Subsidiary conditions and ghosts in dual-resonance models*, Phys. Rev. D 1 (1970) 2933, "
                     "[doi:10.1103/PhysRevD.1.2933](https://doi.org/10.1103/PhysRevD.1.2933).",
          examples={"Basic examples": ["V = virasoro_algebra()\nV.L(2) * V.L(-2)", "commutator(V.L(3), V.L(-3))", "V.L(-1) * V.L(1)"],
                    "Options": ["(lambda V: V.L(2) * V.L(-2))(virasoro_algebra(c=Fraction(1, 2)))"],
                    "Applications": ["# Norm of the level-2 state L(-2)|0>: <0|L(2) L(-2)|0> = c/2 (drop terms with L(n>=0) on the right)",
                                     "(V.L(2) * V.L(-2)).terms()"],
                    "Properties and relations": ["V.check_confluence()['confluent']"]},
          related=["lie_algebra", "algebra", "commutator"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'algebra': 'osc := algebra({a, ad}, {comm(a, ad) = 1})\nosc',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'Algebra.check_confluence': ["B = algebra(['a', 'b'], ['a*a = b', 'b*a = a*b'])\nB.check_confluence(max_degree=4, label_range=1)"],
    'QuotientRing': ["T = QuotientRing([x], [x**2 - a], base=[a])\nT.reduce(x**3)", "Q1 = QuotientRing([x, y], [x**2 - y, y**2 - 1], order='degrevlex', backend='native')\nQ1.order, Q1.backend", "Q2 = QuotientRing([x, y], [x**2 - y, y**2 - 1], order='lex', backend='buchberger')\nQ2.basis"],
    'QuotientRing.branch': ['Z2 = quotient_ring([x], [g*x**2 - u*x + g])\nZ2.branch(x, u, point=oo, leading=u/g, order=3)'],
    'QuotientRing.series': ['Z3 = quotient_ring([x], [g*x**2 - u*x + g])\nZ3.series(x + 1/x, u, point=oo, order=3, branches={x: u/g})'],
    'clifford_algebra': ["Ce = clifford_algebra([[1, 0], [0, -1]], name='e')\nCe.e1 * Ce.e0"],
    'differential_algebra': ["y = symbol('y')\nDy = differential_algebra(var=y, name='E')\nDy.E * y**2"],
    'q_oscillator': ["Qc = q_oscillator(names=('c', 'd'))\nQc.d * Qc.c"],
    'virasoro_algebra': ["virasoro_algebra(c='c', name='M')"],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])

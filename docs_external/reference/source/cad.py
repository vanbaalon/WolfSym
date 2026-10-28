"""Cylindrical algebraic decomposition and real quantifier elimination (core plan C5b)."""
from build_reference import entry

G = ["polynomials"]
SETUP = "from wolfsymb import *\nfrom wolfsymb import cad\nx, y, a, b, c = symbols('x y a b c')"
CREDITS = """
- Projection (C++ on FLINT `fmpz_mpoly`): D. Lazard, *An improved projection for cylindrical algebraic
  decomposition*, 1994, valid for every input (S. McCallum, A. Parusinski, L. Paunescu, *Validity proof of Lazard's
  method for CAD construction*, J. Symbolic Comput. 92 (2019)): leading and trailing coefficients, discriminants,
  resultants; the trailing coefficient only for polynomials that can vanish identically (C. W. Brown, S. McCallum,
  *Enhancements to Lazard's method for cylindrical algebraic decomposition*, CASC 2020). Lazard lifting: a polynomial
  that vanishes identically over a sample is replaced by its Lazard residue (lex-least valuation: S. McCallum,
  H. Hong, *On Lazard's valuation and CAD construction*, arXiv 1501.06563). Equational constraints: S. McCallum,
  ISSAC 1999; J. H. Davenport, A. S. Nair, G. K. Sankaran, A. K. Uncu, *Lazard-style CAD and equational
  constraints*, ISSAC 2023. Up to wave 6: McCallum's projection with C. W. Brown's coefficient chains (J. Symbolic
  Comput. 32 (2001)) and H. Hong's improvement of Collins' projection (ISSAC 1990) as a fallback.
- Decisions and single witnesses: cylindrical algebraic coverings, E. Abraham, J. H. Davenport, M. England,
  G. Kremer, *Deciding the consistency of non-linear real arithmetic constraints with a conflict driven search using
  cylindrical algebraic coverings*, J. Log. Algebr. Methods Program. 119 (2021); quantifiers and Boolean structure:
  J. Nalbach, G. Kremer, *Extensions of the cylindrical algebraic covering method for quantifiers*, arXiv 2411.03070.
  Projection factors that vanish identically over a sample hand the problem to the Lazard CAD.
- Lifting with validated numerics: A. Strzebonski, *Cylindrical algebraic decomposition using validated numerics*,
  J. Symbolic Comput. 41 (2006). Sample coordinates are rationals, exact FLINT `qqbar` numbers (F. Johansson,
  *Calcium*, ISSAC 2021) or Arb balls refined on demand; real roots of stack polynomials are isolated in ball
  arithmetic (Arb `acb_poly_find_roots`, Newton inclusion discs, a conjugate test for reality), and the facts numerics
  cannot prove (a multiple or common root) come from the projection: a factor vanishes at a sample exactly when it is
  recorded there; a unique double or common root is located by the first subresultant. Other degenerate stacks are
  computed exactly over Q(alpha) or Q(alpha)[beta]/(phi): Euclid, Yun's squarefree decomposition (D. Y. Y. Yun, 1976)
  and a coprime basis, with dynamic evaluation (J. Della Dora, C. Dicrescenzo, D. Duval, *About a new method for
  computing in algebraic number fields*, EUROCAL 1985) when phi factors; deeper towers use the norm
  Res_t(h(t), g(t, u)) (B. M. Trager, ISSAC 1976).
- Rational sample points in sectors (simplest rational between the isolating balls), so that full-dimensional cells
  and find_instance witnesses avoid algebraic arithmetic (A. Strzebonski, *Solving systems of strict polynomial
  inequalities*, J. Symbolic Comput. 29 (2000)).
- Quantifier elimination: G. E. Collins, *Quantifier elimination for real closed fields by cylindrical algebraic
  decomposition*, LNCS 33, 1975; G. E. Collins and H. Hong, *Partial cylindrical algebraic decomposition for
  quantifier elimination*, J. Symbolic Comput. 12 (1991).
- Linear equations with a constant coefficient in an existential block are substituted first (V. Weispfenning,
  *The complexity of linear problems in fields*, J. Symbolic Comput. 5 (1988)).
- Virtual substitution for existential blocks in which every atom has degree <= 2 in the eliminated variable
  (V. Weispfenning, *Quantifier elimination for real algebra - the quadratic case and beyond*, AAECC 8 (1997);
  R. Loos, V. Weispfenning, *Applying linear quantifier elimination*, Comput. J. 36 (1993); test points, Gauss
  elimination and the substitution of square-root and infinitesimal terms as in M. Kosta, *New concepts for real
  quantifier elimination by virtual substitution*, PhD thesis, Saarland University, 2016), with the answer simplified
  as in A. Dolzmann, T. Sturm, *Simplification of quantifier-free formulae over ordered fields*, J. Symbolic Comput.
  24 (1997): atoms on irreducible factors, sign sets of one polynomial merged, context simplification, equations
  substituted, absorption. It is used for two existential variables under a parametric equation (the decomposition
  over the free variables is then large) and for one existential variable when the answer is short.
- Time limits inside the projection: FLINT's resultants cannot be interrupted, so larger resultants and
  discriminants use the modular method (G. E. Collins, *The calculation of multivariate polynomial resultants*,
  J. ACM 18 (1971); dense evaluation and interpolation modulo word primes, combined up to the Goldstein-Graham bound,
  A. J. Goldstein, R. L. Graham, SIAM Rev. 16 (1974)) or the subresultant chain (H. Cohen, *A Course in
  Computational Algebraic Number Theory*, Algorithm 3.3.7), both checking the deadline between steps; a
  factorisation whose estimated time exceeds the time left fails at once with E_BUDGET_TIME, and projection
  polynomials above 400000 terms with E_BUDGET_EXPANSION.
- Reimplemented from the papers; no QEPCAD, Redlog, SyNRAC, Tarski, cvc5 or libpoly code is used.
"""
KW = dict(module="wolfsymb.cad", guides=G, setup=SETUP, algorithms=CREDITS, trust="exact: every root comparison is proved "
          "(validated ball arithmetic, exact facts from the projection, exact arithmetic where numerics cannot "
          "decide); the 120-case corpus is proved equivalent to Mathematica")

ENTRIES = [
    entry("cad.cylindrical_decomposition",
          [("cad.cylindrical_decomposition(formula, vars)", "an equivalent formula in cylindrical form: x1 in intervals, "
            "then x2 between bounds that depend on x1, and so on.")],
          aliases=["cylindricalDecomposition", "CylindricalDecomposition"], **KW,
          args={"formula": "Boolean combination (and, or, not) of polynomial relations with rational coefficients",
                "vars": "list of symbols; the first is the outermost (Mathematica's order)"},
          returns="Expr: true, false, or a disjunction of cylindrical conjunctions",
          details=["Mathematica: `CylindricalDecomposition[f, {x1, ..., xn}]`.",
                   "Bounds of degree 1 and 2 are written in radicals, constant bounds as `root` objects (radicals for "
                   "binomials), and other bounds as `indexedRoot(p, xk, j)`, the j-th real root of p in xk "
                   "(Mathematica `Root[p &, j]`).",
                   "Cells are grouped by the outer condition (`0 < x < 1 && (y == f || y == g)`); a section over a "
                   "point is written as its value (`x == 1 && y == 0`) and rational section values are substituted "
                   "into the inner bounds.",
                   "Adjacent cells with the same bounds are merged into one interval; equations in a conjunction are "
                   "used as equational constraints (smaller projection)."],
          examples={"Basic examples": ["cad.cylindrical_decomposition(parse('x^2 + y^2 < 1'), [x, y])",
                                       "%ws\ncylindricalDecomposition({x^2 + y^2 = 1, x > 0}, {x, y})"],
                    "Scope": ["cad.cylindrical_decomposition(parse('x*y > 1 && x + y < 4'), [x, y])",
                              "cad.cylindrical_decomposition(parse('y^3 - x*y + 1 > 0'), [x, y])",
                              "cad.cylindrical_decomposition(parse('eq(y^2, x^3 - x)'), [x, y])",
                              "z, w = symbols('z w')\ncad.cylindrical_decomposition(parse('x^2 + y^2 + z^2 + w^2 < 1'), "
                              "[x, y, z, w])"]},
          related=["cad.reduce_real", "cad.resolve_real", "cad.decompose", "root_intervals"]),

    entry("cad.reduce_real",
          [("cad.reduce_real(formula, vars, exists=(), forall=(), free=None)", "a quantifier-free formula in the "
            "variables vars (or free) equivalent to the formula over the reals, after eliminating exists/forall.")],
          aliases=["Reduce"], **KW,
          options={"exists": "variables bound by an existential quantifier (eliminated)",
                   "forall": "variables bound by a universal quantifier (eliminated)",
                   "free": "the variables of the answer, outermost first (default: vars)"},
          details=["Multivariate counterpart of `reduce_real` (one variable, physics roadmap Stage 9); that function "
                   "is the one exported at top level."],
          examples={"Basic examples": ["cad.reduce_real(parse('x^2 + y^2 < 1 && x + y > 1'), [x, y])",
                                       "cad.reduce_real(parse('x^2 + y^2 < 1 && y > x'), [x], exists=[y])",
                                       "cad.reduce_real(parse('x^2 + y^2 >= 2*a*x*y'), [a], forall=[x, y], free=[a])"]},
          related=["cad.resolve_real", "cad.cylindrical_decomposition", "reduce_real"]),

    entry("cad.resolve_real",
          [("cad.resolve_real(formula, prefix, free=None)", "eliminate the quantifier prefix [(\"exists\" or \"forAll\", "
            "variables), ...] (outermost first) over the reals.")],
          aliases=["resolve", "Resolve"], **KW,
          options={"free": "free variables of the answer, outermost first (default: sorted)",
                   "exists": "alternative to prefix: variables bound by exists", "forall": "variables bound by forAll"},
          details=["Mathematica: `Resolve[ForAll[x, Exists[y, f]], Reals]`. Partial CAD: quantified levels are lifted "
                   "lazily and a stack stops at the first witness (exists) or counterexample (forAll).",
                   "Closed formulas (no free variables) are decided by a cylindrical algebraic covering, which builds "
                   "only the cells around the samples it tries (an exists-forall over eight variables: about 1 ms).",
                   "The answer is in Reduce style: symmetric bounds as `abs(a) <= c`, two open pieces around one "
                   "excluded point as `a != c`.",
                   "Two existential variables under an equation with a parametric coefficient (every atom of degree "
                   "at most 2 in them) are eliminated by virtual substitution; the answer is then not cylindrical "
                   "(`1 < a^2 + b^2`), as Mathematica's Resolve answers.",
                   "A time limit (`with time_limit(2): ...`) is honoured inside the projection: the call returns "
                   "or raises E_BUDGET_TIME within a fraction of a second of the limit."],
          examples={"Basic examples": ["cad.resolve_real(parse('a*x^2 + b*x + c > 0'), [('forAll', [x])], free=[a, b, c])",
                                       "cad.resolve_real(parse('eq(x^2 + a*x + 1, 0)'), exists=[x], free=[a])",
                                       "cad.resolve_real(parse('x^2 + a*x + b >= 0'), forall=[x], free=[a, b])",
                                       "cad.resolve_real(parse('x*y^2 >= 0'), [('exists', [x]), ('forAll', [y])])",
                                       "cad.resolve_real(parse('eq(x^2 + y^2, 1) && eq(x + y, a)'), exists=[x, y], free=[a])",
                                       "cad.resolve_real(parse('a*x^2 + 2*b*x*y + c*y^2 > 0'), [('exists', [a, b, c]), ('forAll', [x, y])])",
                                       "cad.resolve_real(parse('eq(a*x + b*y, 1) && x^2 + y^2 < 1'), exists=[x, y], free=[a, b])",
                                       "%ws\nresolve(x^2 + a*x + 1 = 0, {{\"exists\", {x}}})"]},
          related=["cad.reduce_real", "cad.find_instance_real"]),

    entry("cad.find_instance_real",
          [("cad.find_instance_real(formula, vars, n=1)", "up to n exact real points satisfying the formula; [] proves "
            "there is none.")],
          aliases=["FindInstance"], **KW,
          returns="list of dicts {var: exact value} (rationals, radicals or root objects)",
          details=["Full-dimensional cells are tried first, so rational witnesses are preferred.",
                   "With n=1 a cylindrical algebraic covering searches for the witness (no full projection); an empty "
                   "answer is a proof that the covering intervals cover the whole space."],
          examples={"Basic examples": ["cad.find_instance_real(parse('eq(x^2 + y^2, 1) && x*y > 1/4'), [x, y])",
                                       "cad.find_instance_real(parse('x^2 + y^2 < 0'), [x, y])",
                                       "z, w = symbols('z w')\ncad.find_instance_real(parse('x*y + z*w > 1 && x^3 + y^3 + z^3 + w^3 < 1'), [x, y, z, w])",
                                       "cad.find_instance_real(parse('x^2 + y^2 < 1'), [x, y], n=3)"]},
          related=["cad.reduce_real", "find_instance"]),

    entry("cad.solve_always",
          [("cad.solve_always(equations, vars, params=None)", "the parameter values for which the equations hold "
            "identically in vars (all coefficients vanish).")],
          aliases=["solveAlways", "SolveAlways"], **KW,
          options={"params": "the parameters to solve for (default: the other symbols)"},
          returns="list of dicts parameter -> value (over the complexes, as Mathematica)",
          examples={"Basic examples": ["cad.solve_always([parse('a*x + b - 2*x - 3')], [x])",
                                       "cad.solve_always([parse('a*x^2 + b*x + c')], [x], params=[a, b, c])",
                                       "%ws\nsolveAlways(a*x + b = 2*x + 3, {x})"]},
          related=["solve", "coefficients"]),

    entry("cad.decompose",
          [("cad.decompose(formula, vars, equational=True)", "the CAD itself: a list of `Cell` objects with exact "
            "sample points and truth values.")],
          **KW,
          options={"equational": "use an equation of a conjunction as an equational constraint (smaller projection)"},
          details=["A `Cell` has `index` (Collins index, odd = sector, even = section), `dimension`, `sample` (exact "
                   "values), `levels` (`Level` objects with `Bound`s: the index-th real root of a projection "
                   "polynomial), `truth`, and `condition(vars)`. This is the interface for the roadmap's Stage-9 "
                   "`reduce`/`findInstance` in several variables."],
          examples={"Basic examples": ["cells = cad.decompose(parse('x^2 + y^2 < 1'), [x, y])\nlen(cells), [cl.sample for cl in cells if cl.truth]",
                                       "cad.decompose(parse('x^2 + y^2 < 1'), [x, y], equational=False)[0].index"]},
          related=["cad.cylindrical_decomposition"]),
]

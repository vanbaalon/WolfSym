"""Cylindrical algebraic decomposition and real quantifier elimination (core plan C5b)."""
from build_reference import entry

G = ["polynomials"]
SETUP = "from wolfsymb import *\nfrom wolfsymb import cad\nx, y, a, b, c = symbols('x y a b c')"
CREDITS = """
- Projection (C++ on FLINT `fmpz_mpoly`): S. McCallum, *An improved projection operation for cylindrical algebraic
  decomposition*, 1988 and 1998, with the coefficient chains of C. W. Brown, *Improved projection for cylindrical
  algebraic decomposition*, J. Symbolic Comput. 32 (2001); equational constraints: S. McCallum, *On projection in
  CAD-based quantifier elimination with equational constraints*, ISSAC 1999. Inputs that are not well oriented fall
  back to the projection of G. E. Collins with H. Hong's improvement, *An improvement of the projection operator in
  cylindrical algebraic decomposition*, ISSAC 1990.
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
- Reimplemented from the papers; no QEPCAD, Redlog, SyNRAC, Tarski, cvc5 or libpoly code is used.
"""
KW = dict(module="wolfsymb.cad", guides=G, setup=SETUP, algorithms=CREDITS, trust="exact: every root comparison is proved "
          "(validated ball arithmetic, exact facts from the projection, exact arithmetic where numerics cannot "
          "decide); the 65-case corpus is proved equivalent to Mathematica")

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
                   "The answer is in Reduce style: symmetric bounds as `abs(a) <= c`, two open pieces around one "
                   "excluded point as `a != c`."],
          examples={"Basic examples": ["cad.resolve_real(parse('a*x^2 + b*x + c > 0'), [('forAll', [x])], free=[a, b, c])",
                                       "cad.resolve_real(parse('eq(x^2 + a*x + 1, 0)'), exists=[x], free=[a])",
                                       "cad.resolve_real(parse('x^2 + a*x + b >= 0'), forall=[x], free=[a, b])",
                                       "cad.resolve_real(parse('x*y^2 >= 0'), [('exists', [x]), ('forAll', [y])])",
                                       "cad.resolve_real(parse('eq(x^2 + y^2, 1) && eq(x + y, a)'), exists=[x, y], free=[a])",
                                       "%ws\nresolve(x^2 + a*x + 1 = 0, {{\"exists\", {x}}})"]},
          related=["cad.reduce_real", "cad.find_instance_real"]),

    entry("cad.find_instance_real",
          [("cad.find_instance_real(formula, vars, n=1)", "up to n exact real points satisfying the formula; [] proves "
            "there is none.")],
          aliases=["FindInstance"], **KW,
          returns="list of dicts {var: exact value} (rationals, radicals or root objects)",
          details=["Full-dimensional cells are tried first, so rational witnesses are preferred."],
          examples={"Basic examples": ["cad.find_instance_real(parse('eq(x^2 + y^2, 1) && x*y > 1/4'), [x, y])",
                                       "cad.find_instance_real(parse('x^2 + y^2 < 0'), [x, y])",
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

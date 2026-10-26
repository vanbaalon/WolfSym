"""Reference sources: argument continuation of hypergeometric functions (HG3: HG-08, HG-09, HG-10;
docs/hypergeom-contract.md): the 2F1 transformation graph, certified holonomic path transport, germs with path
classes, connection and monodromy matrices, asymptotic expansions with sectors."""

from build_reference import entry

G = ["hypergeometric-continuation"]
SETUP = ("from wolfsymb.hypergeom import *\n"
         "from wolfsymb.hypergeom.continuation import arb_jet, Infinity\n"
         "import mpmath\n"
         "z = symbol('z')\n"
         "F = hypergeometric2F1(1, 1, 2, z)            # = -log(1 - z)/z\n")
M = "wolfsymb.hypergeom"

GUIDE = dict(
    name="hypergeometric-continuation",
    title="Hypergeometric continuation, monodromy and asymptotics",
    summary="""
The branch of a hypergeometric value is part of the value. A germ is (ODE, point, certified jet, path class):
`hyper_germ` gives the principal germ (Mathematica's branch: continuous from below on the cut of q+1Fq),
`hyper_continue` carries it along an exact polygonal path by certified Taylor steps (NumGfun design: the
coefficient recurrence of the ODE, rigorous majorant tail bounds, steps inside the disks of convergence,
precision escalation) and records the path's homotopy class, so germs at the same point on different sheets
are different objects. Local Frobenius bases with logarithms at regular singular points give connection and
monodromy matrices; the 2F1 transformation graph (Euler, Pfaff, 1−z, 1/z, 1/(1−z), 1−1/z) carries Gamma
coefficients and branch actions; asymptotic expansions state their sector, constants and remainder bound
(certified, or explicitly heuristic). Gates: one loop of 2F1(1,1;2;z) around z = 1 changes the value by
−2πi/z0 to 90 digits; above/below the cut give conjugate values; remote 2F1 values agree with Arb to 80 digits.
""",
    sections=[
        ("Germs and paths", ["hypergeom.hyper_germ", "hypergeom.hyper_continue", "hypergeom.Germ",
                             "hypergeom.ContinuationPath"]),
        ("Connection and monodromy", ["hypergeom.hyper_connection_matrix", "hypergeom.hyper_monodromy"]),
        ("General linear ODEs", ["hypergeom.LinearODE", "hypergeom.LocalBasis", "hypergeom.transition_matrix",
                                 "hypergeom.connection_matrix", "hypergeom.monodromy_matrix"]),
        ("Transformations", ["hypergeom.hyper_transform", "hypergeom.hyper_transformations"]),
        ("Asymptotics", ["hypergeom.hyper_asymptotic"]),
    ],
    tutorial="""
```python
from wolfsymb import *
from wolfsymb.hypergeom import *
z = symbol("z")
F = hypergeometric2F1(1, 1, 2, z)                       # -log(1 - z)/z
g = hyper_germ(F, at=rational(1, 2), digits=100)        # the principal germ: 2 log 2
loop = ContinuationPath.circle(centre=1, through=rational(1, 2))
g1 = hyper_continue(g, loop, digits=100)
g1.value - g.value                                      # -4 pi i, certified to 100 digits
g1.sheet, g1 == g                                       # Sheet(z = 1/2, g[1]), False
hyper_monodromy(F, around=1, basis="local").matrix      # [[1, 2 pi i], [0, 1]]: log(1-z) -> log(1-z) + 2 pi i
hyper_asymptotic(hypergeometricU(symbol("a"), symbol("b"), z), z, direction=0).leading   # z^(-a)
```
""",
)

TRANSPORT_ALG = """
- Ordinary points: Taylor expansion of the jet basis by the coefficient recurrence of sum p_k(z) D^k; the
  coefficients are computed in floating point and the error f - f_N is bounded through the residual
  q = L f_N with the majorant method (Cauchy majorant of the companion system in scaled coordinates
  s^i f^(i), the majorant equation solved in closed form), so the bound covers truncation and rounding.
  Steps stay inside a certified disk free of zeros of the leading coefficient (Braess–Hadeler inclusion of
  the roots) with a safety factor; transition matrices are multiplied along the polygon; the working precision
  is raised until the requested digits are reached.
- Regular singular points: the canonical Frobenius basis t^(λ+n_i) log^k(t)/k! + … from the θ-form
  Σ t^j Q_j(θ) (logarithms when indicial roots differ by integers, decided exactly), with a geometric majorant
  of the coefficient vectors beyond the last indicial root and Cauchy bounds for the derivatives.
- Homotopy classes: the reduced word of ray crossings (one ray per finite singular point) in the free group.
- M. Mezzarobba, *NumGfun: a package for numerical and analytic computation with D-finite functions*, ISSAC
  2010, [arXiv:1002.3077](https://arxiv.org/abs/1002.3077); *Rigorous multiple-precision evaluation of
  D-finite functions in SageMath*, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967); *Truncation bounds for
  differentially finite series*, Ann. H. Lebesgue 2 (2019). D. Braess, K. P. Hadeler, *Simultaneous inclusion
  of the zeros of a polynomial*, Numer. Math. 21 (1973). Arb/FLINT ball arithmetic (F. Johansson).
"""

ASY_ALG = """
- q+1Fq at z → ∞ and z → 1: F = Σ C_j y_j in the Frobenius basis at the point, C_j from the certified
  connection matrix (exact Gamma quotients for 2F1 off resonance, DLMF 15.8.2, 15.10.21), exact series
  coefficients from the recurrence, remainder from the kernel's majorant (convergent expansions).
- Kummer U, M: DLMF 13.7.2–13.7.3; the U remainder by DLMF 13.7.5 (F. W. J. Olver, *Asymptotics and Special
  Functions*, 1974, §7.10) applied for |ph z| ≤ π/2 and |z| ≥ 2|b − 2a|; elsewhere the first omitted terms,
  labelled heuristic.
"""

ENTRIES = [
    entry("hypergeom.hyper_germ",
          [("hypergeom.hyper_germ(F, at=z0, digits=30)",
            "the principal germ of the hypergeometric function F at the exact point z0: the certified jet "
            "(F, F', …), its path from the root and its sheet."),
           ("hypergeom.hyper_germ(F, path=P)", "the principal germ at P.start continued along P.")],
          module=M,
          summary="Germs of hypergeometric functions on the principal sheet (HGE §4.3, §8.3).",
          details=["The root of a pFq (p ≤ q + 1) is the series at 0 (the exponent-0 element of the Frobenius "
                   "basis there); the principal path is the segment from 0, passing below z = 1 for real z > 1 "
                   "(Mathematica's branch). The value is computed by certified transport, independently of the "
                   "Arb evaluator of the heads.",
                   "U(a, b, z): Arb's principal value (continuous from above on the cut z < 0) at the point; "
                   "other sheets by transport.",
                   "Parameters must be numeric (exact or closed numeric expressions)."],
          setup=SETUP,
          examples={"Basic examples": ["g = hyper_germ(F, at=rational(1, 2), digits=40)\ng.value",
                                       "g.sheet", "g.jet"],
                    "Scope": ["# on the cut z > 1: the limit from below\n"
                              "hyper_germ(F, at=2, digits=20).value",
                              "G = hypergeometric2F1(rational(1, 3), rational(-2, 7), rational(5, 4), z)\n"
                              "g = hyper_germ(G, at=10*I, digits=30)\n"
                              "g.value.agrees(arb_jet(G, 10*I, 1, 40)[0], 30)",
                              "hyper_germ(hypergeometricPFQ([rational(1, 2), rational(1, 3), rational(1, 5)], "
                              "[rational(7, 4), rational(3, 2)], z), at=-3 + 2*I, digits=20).value"],
                    "Options": ["hyper_germ(F, at=rational(1, 2), branch='principal', digits=15).value",
                                "# path=: the principal germ at path.start, continued along the path\n"
                                "hyper_germ(F, path=ContinuationPath([rational(1, 2), 1 + I/2, 2]), digits=15).value"],
                    "Properties and relations": ["print(hyper_germ(F, at=-2*I, digits=20).explain())"],
                    "Possible issues": ["try:\n    hyper_germ(F, at=1)\nexcept Exception as e:\n    "
                                        "print(type(e).__name__)"]},
          errors={"E_UNSUPPORTED_DOMAIN": "a singular point, a path through one, or symbolic parameters",
                  "E_PARAMETER_POLE": "a lower parameter at a pole of the ordinary function",
                  "E_NO_CERTIFIED_METHOD": "a divergent pFq (p > q + 1)",
                  "E_BRANCH_REQUIRED": "branch other than 'principal' without a path"},
          trust="numerically_enclosed (certified Taylor/Frobenius transport)",
          algorithms=TRANSPORT_ALG, related=["hypergeom.hyper_continue", "hypergeom.Germ"], guides=G),
    entry("hypergeom.hyper_continue",
          [("hypergeom.hyper_continue(germ, path, digits=None)",
            "the germ continued along an exact ContinuationPath starting at its point; the sheet records the "
            "path class (germs at the same point with non-homotopic paths are unequal)."),
           ("hypergeom.hyper_continue(F, path)", "the principal germ of F at path.start, continued.")],
          module=M,
          summary="Analytic continuation along a path, with the sheet recorded (HGE §8.2-8.3, §12.4).",
          details=["Values are recomputed from the root along the whole path at the requested precision, so "
                   "chained continuations do not lose accuracy.",
                   "The sheet is the reduced word of loops around the singular points (one ray per point)."],
          setup=SETUP,
          examples={"Basic examples": [
              "g = hyper_germ(F, at=rational(1, 2), digits=60)\n"
              "loop = ContinuationPath.circle(centre=1, through=rational(1, 2))\n"
              "g1 = hyper_continue(g, loop, digits=60)\n"
              "g1.value - g.value",
              "with mpmath.workdps(80):\n    print((g1.value - g.value).agrees(-4 * mpmath.pi * 1j, 55))",
              "g1.sheet, g1 == g"],
              "Scope": ["# above versus below the cut: conjugate values\n"
                        "up = hyper_continue(F, ContinuationPath.to(2, start=rational(1, 2), passing='above_1'), digits=20)\n"
                        "lo = hyper_continue(F, ContinuationPath.to(2, start=rational(1, 2), passing='below_1'), digits=20)\n"
                        "up.value, lo.value, up.value.overlaps(lo.value.conjugate())"],
              "Options": ["hyper_continue(F, ContinuationPath([0, -I, 2]), precision_bits=80).value"],
              "Properties and relations": ["back = hyper_continue(g1, loop.reversed(), digits=60)\nback == g"]},
          errors={"E_UNSUPPORTED_DOMAIN": "the path does not start at the germ, or passes through a singular point"},
          trust="numerically_enclosed",
          algorithms=TRANSPORT_ALG, related=["hypergeom.hyper_germ", "hypergeom.ContinuationPath"], guides=G),
    entry("hypergeom.Germ",
          [("Germ", "a certified germ: spec, system, point, jet, value, path, sheet, digits, trust, explain(), "
                    "as_result(), continue_along(path).")],
          module=M,
          summary="A germ of a hypergeometric function (value + branch).",
          details=["Equality: same function, same point, same sheet (the path class); values are not compared.",
                   "`as_result()` gives a HyperResult (value, trust, plan with explain(), sheet, path)."],
          setup=SETUP,
          examples={"Basic examples": ["g = hyper_germ(F, at=-1, digits=25)\ng.value, g.derivative(1)",
                                       "g.as_result().plan.explain()"]},
          related=["hypergeom.hyper_germ"], guides=G),
    entry("hypergeom.ContinuationPath",
          [("hypergeom.ContinuationPath([z0, z1, ...])", "an exact polygonal path (Gaussian rational waypoints)."),
           ("ContinuationPath.circle(centre, through=z0, orientation='ccw')", "a closed polygon around centre."),
           ("ContinuationPath.loop(around, basepoint, radius=None)", "a lasso around a point or 'infinity'."),
           ("ContinuationPath.to(end, start=0, passing='above_1')",
            "start → s ± i·height → end: passing above (or below) the point s.")],
          module=M,
          summary="Exact continuation paths and their homotopy classes (HGE §4.3).",
          details=["Floats are taken at their exact binary values; complex points as Gaussian rationals.",
                   "`word(singular_points)`: the reduced word, (index, ±1) per counterclockwise/clockwise crossing "
                   "of the ray s + u·i above each singular point.",
                   "Paths compose with `+`; `reversed()` inverts."],
          setup=SETUP,
          examples={"Basic examples": ["P = ContinuationPath.to(2, start=rational(1, 2), passing='above_1')\nP",
                                       "P.word([0, 1])",
                                       "loop = ContinuationPath.circle(centre=1, through=rational(1, 2), vertices=8)\n"
                                       "loop.word([0, 1]), (loop + loop.reversed()).word([0, 1])"],
                    "Scope": ["ContinuationPath.loop('infinity', rational(1, 2) + I/2).word([0, 1])"],
                    "Options": ["ContinuationPath(0, waypoints=[1 + I, 3 + I], end=3)"]},
          related=["hypergeom.hyper_continue"], guides=G),
    entry("hypergeom.hyper_connection_matrix",
          [("hypergeom.hyper_connection_matrix(F, from_=0, to=1, path=None, digits=30)",
            "the certified matrix expressing the local basis at from_ in the local basis at to (Frobenius bases "
            "at singular points, jets at ordinary points).")],
          module=M,
          summary="Connection matrices between local bases (HGE §8.1-8.2).",
          details=["Default paths: the segment between finite points; to/from infinity along the negative real "
                   "axis (where (−z)^(−a) is principal).",
                   "Bases: `hyper_system(F).local_basis(point)` (t = z at 0, t = 1 − z at 1, t = −1/z at ∞)."],
          setup=SETUP,
          examples={"Basic examples": [
              "G = hypergeometric2F1(rational(1, 3), rational(-2, 7), rational(5, 4), z)\n"
              "C = hyper_connection_matrix(G, 0, 1, digits=20)\nC.matrix",
              "print(C.explain())",
              "# from_=, to=, path=: around the other side of 0 to infinity\n"
              "hyper_connection_matrix(G, from_=0, to='infinity', path=[0, -I, Infinity(-1)], digits=15).matrix",
              "# the series F (second element at 0) in the basis at 1: DLMF 15.10.21's Gamma quotients\n"
              "with mpmath.workdps(30):\n"
              "    a, b, c = mpmath.mpf(1)/3, mpmath.mpf(-2)/7, mpmath.mpf(5)/4\n"
              "    print(C[0, 1].agrees(mpmath.gamma(c)*mpmath.gamma(c-a-b)/(mpmath.gamma(c-a)*mpmath.gamma(c-b)), 18))"]},
          trust="numerically_enclosed",
          algorithms=TRANSPORT_ALG, related=["hypergeom.hyper_monodromy", "hypergeom.LocalBasis"], guides=G),
    entry("hypergeom.hyper_monodromy",
          [("hypergeom.hyper_monodromy(F, around=1, basepoint=None, basis='jets', digits=30)",
            "the monodromy matrix of a loop around 0, 1 or 'infinity' (positive orientation), in jets at the "
            "base point or in the local Frobenius basis (basis='local').")],
          module=M,
          summary="Monodromy matrices (HGE §8.3, H-B11).",
          details=["Right action: the continued basis is basis · M; in jets M = T(loop).",
                   "In the local basis the matrix is exp(2πiλ) on each exponent, times the unipotent log part."],
          setup=SETUP,
          examples={"Basic examples": ["hyper_monodromy(F, around=1, basis='local', digits=20).matrix",
                                       "G = hypergeometric2F1(rational(1, 3), rational(-2, 7), rational(5, 4), z)\n"
                                       "hyper_monodromy(G, around=0, basis='local', digits=15).matrix"],
                    "Options": ["hyper_monodromy(F, around=1, orientation='cw', digits=15).matrix",
                                "hyper_monodromy(F, around=1, loop=ContinuationPath.circle(centre=1, through=rational(1, 2), "
                                "turns=2), digits=15).matrix"],
                    "Properties and relations": [
                        "b = rational(1, 2) + I/2\n"
                        "Ms = [hyper_monodromy(F, around=p, basepoint=b, digits=20).matrix for p in (0, 1, 'infinity')]\n"
                        "(Ms[2] @ Ms[1] @ Ms[0]).contains_identity()"]},
          trust="numerically_enclosed",
          algorithms=TRANSPORT_ALG, related=["hypergeom.hyper_connection_matrix"], guides=G),
    entry("hypergeom.LinearODE",
          [("hypergeom.LinearODE([p_0, p_1, ..., p_r])",
            "the operator Σ p_k(z) D^k with exact polynomial coefficients (coefficient lists or polynomials with "
            "variable=).")],
          module=M,
          summary="Linear ODEs with polynomial coefficients for certified transport.",
          details=["`theta_form(point, sigma)`, `exponents(point)`, `local_basis(point)`, `singular_points()`."],
          setup=SETUP,
          examples={"Basic examples": ["L = LinearODE([[1], [], [1]])     # y'' + y = 0\ntransition_matrix(L, [0, 1], digits=15)",
                                       "LinearODE([[], [1], [0, 1]]).local_basis(0)    # z y'' + y' = 0: 1, log z"],
                    "Options": ["L = LinearODE([1, 0, 1 + z**2], variable=z, singular=[I, -I], name='(1 + z^2) y + y')\n"
                                "L, L.singular_points()"]},
          related=["hypergeom.transition_matrix", "hypergeom.LocalBasis"], guides=G),
    entry("hypergeom.LocalBasis",
          [("LocalBasis", "the canonical Frobenius basis at a regular singular point: elements t^(λ+n) log^k(t)/k! "
                          "+ …, coordinate t = σ(z − s) or σ/z, principal branch where the basis meets a path.")],
          module=M,
          summary="Local Frobenius bases with logarithms (HGE §8.1).",
          details=["`elements`, `groups` (exponents modulo the integers, exact), `coefficients(n)`, `radius()`, "
                   "`describe()`."],
          setup=SETUP,
          examples={"Basic examples": ["from wolfsymb.hypergeom.continuation import hyper_system\n"
                                       "B = hyper_system(F).local_basis(1)\nB.describe()",
                                       "B.coefficients(3, 10)[1]"]},
          related=["hypergeom.LinearODE", "hypergeom.connection_matrix"], guides=G),
    entry("hypergeom.transition_matrix",
          [("hypergeom.transition_matrix(ode, path, digits=30)",
            "the certified transition matrix of the jets (f, …, f^(r−1)) along a path of ordinary points.")],
          module=M,
          summary="Certified transition matrices (NumGfun-style Taylor transport).",
          setup=SETUP,
          examples={"Basic examples": ["transition_matrix(LinearODE([[1], [], [1]]), [0, 2*I, 3], digits=15)"]},
          trust="numerically_enclosed",
          algorithms=TRANSPORT_ALG, related=["hypergeom.connection_matrix"], guides=G),
    entry("hypergeom.connection_matrix",
          [("hypergeom.connection_matrix(ode, path, src=None, dst=None, digits=30)",
            "Φ_dst⁻¹ T(path) Φ_src for local bases src/dst (or jets at the ends).")],
          module=M,
          summary="Connection matrices of any Fuchsian-at-the-ends ODE.",
          setup=SETUP,
          examples={"Basic examples": ["L = LinearODE([[], [1], [0, 1]])\nB = L.local_basis(0)\n"
                                       "connection_matrix(L, [0, 1], src=B, digits=15)   # (1, log z) jets at 1",
                                       "connection_matrix(L, [1, 0], dst=B, digits=15)   # jets at 1 in the basis (1, log z)"]},
          related=["hypergeom.transition_matrix", "hypergeom.monodromy_matrix"], guides=G),
    entry("hypergeom.monodromy_matrix",
          [("hypergeom.monodromy_matrix(ode, loop, basis=None, digits=30)",
            "the monodromy of a closed path, in jets at its base point or in a local basis.")],
          module=M,
          summary="Monodromy of a closed path for any linear ODE.",
          setup=SETUP,
          examples={"Basic examples": ["L = LinearODE([[], [1], [0, 1]])\n"
                                       "monodromy_matrix(L, ContinuationPath.circle(centre=0, through=1), basis=L.local_basis(0), digits=15)"]},
          related=["hypergeom.connection_matrix"], guides=G),
    entry("hypergeom.hyper_transform",
          [("hypergeom.hyper_transform(F, to='1-z')",
            "2F1 rewritten by an edge of the transformation graph: 'euler', 'pfaff', '1-z', '1/z', '1/(1-z)', "
            "'1-1/z', with Gamma coefficients and principal branch factors.")],
          module=M,
          summary="The 2F1 transformation graph (HGE §8.1, DLMF 15.8).",
          details=["Resonant parameters (c − a − b or a − b an integer) go to the combined limit "
                   "(hyper_parameter_limit), never to Γ(0); without it ResonanceNeedsLimit.",
                   "On the cut z > 1 the principal powers give the limit from below (Mathematica's convention)."],
          setup=SETUP,
          examples={"Basic examples": ["a, b, c = rational(1, 3), rational(-2, 7), rational(5, 4)\n"
                                       "hyper_transform(hypergeometric2F1(a, b, c, z), '1/z')",
                                       "hyper_transform(hypergeometric2F1(a, b, c, z), to='pfaff')"],
                    "Properties and relations": [
                        "from wolfsymb.hypergeom.transform import TRANSFORMATIONS, hyper_2f1_transform_eval\n"
                        "TRANSFORMATIONS['1-z'].branch_action(rational(1, 3), rational(-2, 7), rational(5, 4))",
                        "v, rep = hyper_2f1_transform_eval(rational(1, 3), rational(-2, 7), rational(5, 4), rational(11, 10), 20)\n"
                        "print(rep.explain())"]},
          errors={"E_RESONANCE": "a resonant edge without a combined limit"},
          related=["hypergeom.hyper_transformations", "hypergeom.hyper_parameter_limit"], guides=G),
    entry("hypergeom.hyper_transformations",
          [("hypergeom.hyper_transformations(F)", "the edges of the 2F1 graph that apply to F (non-resonant).")],
          module=M,
          summary="Applicable 2F1 transformations.",
          setup=SETUP,
          examples={"Basic examples": ["[t.name for t in hyper_transformations(F)]   # 2F1(1,1;2;z) is resonant at 1 and oo"]},
          related=["hypergeom.hyper_transform"], guides=G),
    entry("hypergeom.hyper_asymptotic",
          [("hypergeom.hyper_asymptotic(F, z, limit='infinity', direction=0, terms=8)",
            "the expansion of F as z → limit along ph z = direction: formal series, leading term, sector, "
            "connection constants, Stokes lines and a remainder bound (certified or heuristic).")],
          module=M,
          summary="Asymptotic expansions with sectors (HGE §7, §12.3).",
          details=["q+1Fq at ∞ and at 1: convergent Frobenius expansions (logarithms when resonant) with certified "
                   "constants and remainders; symbolic parameters for 2F1 off resonance.",
                   "Kummer U and M: DLMF 13.7 with sectors and Stokes lines; the U remainder is certified for "
                   "|ph z| ≤ π/2, |z| ≥ 2|b − 2a|, otherwise heuristic. `require_remainder_bound=True` refuses "
                   "heuristic bounds.",
                   "`evaluate(z)` returns (value, bound) for numeric parameters."],
          setup=SETUP,
          examples={"Basic examples": ["a, b = symbols('a b')\n"
                                       "A = hyper_asymptotic(hypergeometricU(a, b, z), z, 'infinity', direction=0, terms=3)\n"
                                       "A.leading",
                                       "A.formal_series", "A.sector"],
                    "Scope": ["A = hyper_asymptotic(hypergeometric2F1(rational(1, 3), rational(4, 3), rational(5, 2), z), "
                              "z, 'infinity', terms=4)\nA.formal_series",
                              "A.evaluate(-20, 20)",
                              "# near z = 1 (resonant c - a - b = 0: log(1 - z))\n"
                              "hyper_asymptotic(hypergeometric2F1(rational(1, 3), rational(2, 3), 1, z), variable=z, limit=1, "
                              "terms=2, digits=20, parameters='fixed', branch='principal').formal_series",
                              "hyper_asymptotic(hypergeometric1F1(rational(1, 3), rational(5, 2), z), z, direction=0.3, "
                              "terms=3).stokes_lines"],
                    "Possible issues": ["U = hypergeometricU(rational(1, 3), rational(5, 2), z)\n"
                                        "try:\n    hyper_asymptotic(U, z, direction=3.0, require_remainder_bound=True)\n"
                                        "except Exception as e:\n    print(type(e).__name__)"]},
          errors={"E_NO_CERTIFIED_METHOD": "require_remainder_bound=True where only a heuristic bound exists",
                  "E_BRANCH_REQUIRED": "a non-principal branch (continue the germ instead)"},
          algorithms=ASY_ALG, related=["hypergeom.hyper_connection_matrix", "hypergeom.hyper_germ"], guides=G),
]

# top-level names (wolfsymb.hyper_germ, ...) and script names of the engine's continuation functions
_TOP = {
    "hypergeom.hyper_germ": (["hyper_germ", "hyperGerm"], "hyperGerm(hypergeometric2F1(1/3, 1/2, 1/5, z), 1/2, 20)"),
    "hypergeom.hyper_continue": (["hyper_continue", "hyperContinue"],
                                 "hyperContinue(hypergeometric2F1(1, 1, 2, z), {1/2, 1 + I, 2}, 20)\n"
                                 "hyperContinue(hypergeometric2F1(1, 1, 2, z), {1/2, 1 - I, 2}, 20)"),
    "hypergeom.hyper_monodromy": (["hyper_monodromy", "hyperMonodromy"],
                                  "hyperMonodromy(hypergeometric2F1(1, 1, 2, z), 1, 15)"),
    "hypergeom.hyper_asymptotic": (["hyper_asymptotic", "hyperAsymptotic"],
                                   "hyperAsymptotic(hypergeometricU(a, b, x), x, \"infinity\", 3)"),
    "hypergeom.ContinuationPath": (["ContinuationPath"], None),
}
for _e in ENTRIES:
    if _e.name in _TOP:
        _al, _ws = _TOP[_e.name]
        _e.aliases = sorted(set(_e.aliases) | set(_al))
        if _ws:
            _e.examples.setdefault("Scripts", []).append("%ws\n" + _ws)
del _e, _al, _ws

# ---- option texts (several options share one docstring paragraph; these are the per-option texts)
OPTION_TEXT = {
    "hypergeom.hyper_germ": {
        "at": "the exact point z0 (default: F's own argument when it is a number)",
        "path": "continue the principal germ at path.start along this ContinuationPath (as hyper_continue)",
        "branch": "only 'principal' without a path: the value continuous from below on the cut of q+1Fq (from above "
                  "for U); other sheets need a path"},
    "hypergeom.hyper_continue": {
        "digits": "correct digits of the jet at the end (default: the germ's digits)",
        "precision_bits": "the same target in bits (used when digits is not given)"},
    "hypergeom.ContinuationPath": {
        "waypoints": "intermediate vertices when the path is given as ContinuationPath(start, waypoints=..., end=...)",
        "end": "the last vertex in the start/waypoints/end form"},
    "hypergeom.hyper_connection_matrix": {
        "from_": "the source: a singular point (0, 1, 'infinity': its Frobenius basis) or an ordinary point (the jets)",
        "to": "the target point, as from_",
        "path": "an exact polygon from from_ to to (default: the segment; to or from infinity along the negative real "
                "axis); Infinity(direction) marks the end at infinity"},
    "hypergeom.hyper_monodromy": {
        "around": "the singular point encircled: 0, 1 or 'infinity'",
        "basepoint": "the exact base point of the lasso (default 1/2 for 0 and 1, 2i for infinity)",
        "basis": "'jets' (default): the transition matrix of the jets at the base point; 'local': in the Frobenius "
                 "basis at the point",
        "loop": "a closed ContinuationPath used instead of the default lasso",
        "orientation": "'ccw' (default, positive) or 'cw'"},
    "hypergeom.LinearODE": {
        "variable": "the variable when the coefficients are given as polynomial expressions instead of coefficient lists",
        "singular": "the finite singular points, exactly (otherwise isolated numerically from the leading coefficient)",
        "name": "a display name"},
    "hypergeom.connection_matrix": {
        "src": "the LocalBasis at the start (None: the jets there)",
        "dst": "the LocalBasis at the end (None: the jets there)"},
    "hypergeom.monodromy_matrix": {"basis": "a LocalBasis to express the monodromy in (None: the jets at the base "
                                            "point)"},
    "hypergeom.hyper_transform": {"to": "the edge: 'euler', 'pfaff', '1-z', '1/z', '1/(1-z)' or '1-1/z'"},
    "hypergeom.hyper_asymptotic": {
        "variable": "the variable that tends to the limit (default: the head's symbolic argument)",
        "limit": "'infinity' (or oo; default) or 1 (q+1Fq only)",
        "direction": "the ray ph z = direction (radians) along which the limit is taken (default 0)",
        "terms": "number of terms of the formal series (default 8)",
        "parameters": "only 'fixed' parameters are implemented (large-parameter asymptotics raise)",
        "branch": "only None (the principal branch); continued sheets go through hyper_continue",
        "require_remainder_bound": "True refuses an expansion whose remainder bound is only heuristic "
                                   "(NoCertifiedMethod)",
        "digits": "digits of the numerical connection constants and of evaluate()"},
}
for _e in ENTRIES:
    for _k, _v in OPTION_TEXT.get(_e.name, {}).items():
        _o = _e.options.get(_k)
        _e.options[_k] = dict(_o, doc=_v) if isinstance(_o, dict) else _v
del _e

# ---- details for the general-ODE records
_MORE_DETAILS = {
    "hypergeom.transition_matrix": [
        "T maps the jet (f, f', ..., f^(r−1)) at path[0] to the jet at path[−1] for every solution; the path must "
        "avoid the singular points (UnsupportedDomainError otherwise). Entries are certified complex balls "
        "(a BallMatrix: `[i, j]`, `@`, `to_lists()`, `max_radius()`, `contains_identity()`).",
        "Works for any LinearODE with polynomial coefficients, not only hypergeometric equations."],
    "hypergeom.connection_matrix": [
        "Columns: the source basis elements expressed in the target basis. A LocalBasis at a regular singular "
        "point may be an end of the path (the path starts or ends at the singular point); jets are used at "
        "ordinary points."],
    "hypergeom.monodromy_matrix": [
        "Right action: continuing the basis around the loop gives basis · M. With a LocalBasis at the encircled "
        "point the matrix is diagonal e^(2πiλ) blocks times the unipotent logarithmic part."],
    "hypergeom.hyper_transformations": [
        "Each item is a transformation edge (`name`, `dlmf`, `region`, `terms` with the Gamma coefficients, `branch_action`); edges that would "
        "need Γ at a pole (resonant parameters) are omitted - hyper_parameter_limit handles those cases."],
}
_SUMMARIES = {
    "hypergeom.transition_matrix": "Certified transition matrix of a linear ODE along a path of ordinary points "
                                   "(NumGfun-style Taylor transport).",
    "hypergeom.hyper_transformations": "The edges of the 2F1 transformation graph that apply to a given 2F1 "
                                       "(non-resonant ones).",
}
for _e in ENTRIES:
    _e.details = list(_e.details) + _MORE_DETAILS.get(_e.name, [])
    _e.summary = _SUMMARIES.get(_e.name, _e.summary)
del _e

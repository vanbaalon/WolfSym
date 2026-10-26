"""Reference sources: the hypergeometric functions (HG-01..HG-03; docs/hypergeom-contract.md)."""

from build_reference import entry

G = ["hypergeometric"]
SETUP = "x, z, a, b, c, u = symbols('x z a b c u')\n"

GUIDE = dict(
    name="hypergeometric",
    title="Hypergeometric functions",
    summary="""
The hypergeometric heads 0F1, 1F1 (Kummer M), U (Tricomi), 2F1 (Gauss) with their regularized forms and the
generalized pFq, with Mathematica's names, argument order and principal values (2F1: cut (1, ∞), continuous
from below; U: cut (−∞, 0]). Values are certified balls by Arb (acb_hypgeom), with the exact-integer-difference
flags of 2F1 and terminating series summed exactly; the ordinary functions raise ParameterPole at a genuine
lower-parameter pole, where the regularized forms are finite. Derivatives and series in z are closed forms;
hyper_simplify rewrites special cases (polynomials, elementary, Bessel, erf, incomplete gamma, elliptic K/E,
Gauss/Kummer/Bailey values) only when their preconditions are decided. 341 reference points agree with
Mathematica 15 to at least 45 digits, including the points on the cuts.
""",
    sections=[
        ("Heads", ["hypergeometric0F1", "hypergeometric1F1", "hypergeometricU", "hypergeometric2F1",
                   "hypergeometricPFQ"]),
        ("Regularized forms", ["hypergeometric0F1Regularized", "hypergeometric1F1Regularized",
                               "hypergeometric2F1Regularized", "hypergeometricPFQRegularized"]),
        ("The engine", ["hyper", "hyper_eval", "hypergeom.hyper_plan", "hyper_simplify"]),
        ("Appell functions", ["appellF1", "appellF2", "appellF3", "appellF4"]),
        ("Parameter derivatives", ["hypergeom.pfq_derivative_node"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, a, b, c = symbols("x a b c")
F = hyper([a, b], [c], x)                       # hypergeometric2F1(a, b, c, x)
diff(F, x)                                      # a b/c 2F1(a+1, b+1; c+1; x)
series(F, x, 0, 2)                              # 1 + a b x/c + ...
evaluate(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(1, 5), 3), backend="arb", digits=30)
hyper_simplify(hyper([-2, b], [c], x))          # 1 - 2 b x/c + b (b+1) x^2/(c (c+1))
hyper_simplify(hyper([Fraction(1, 2), Fraction(1, 2)], [2], 1))   # Gauss: 4/pi
hyper_eval(hyper([1, 1], [0], x, regularized=True), z=0).trust   # 'symbolically_certified'
```
""",
)

ARB = """
- Values: F. Johansson, "Computing hypergeometric functions rigorously", ACM Trans. Math. Softw. 45 (2019),
  [arXiv:1606.06977](https://arxiv.org/abs/1606.06977); FLINT/Arb `acb_hypgeom_0f1`, `_1f1`, `_u`, `_2f1`
  (with the flags for exact integer parameter differences), `_pfq`.
- Conventions and identities: NIST DLMF chapters 13 (Kummer), 15 (Gauss), 16 (generalized), 10 (Bessel),
  [dlmf.nist.gov](https://dlmf.nist.gov); Mathematica's documentation of Hypergeometric2F1 etc.
- Oracle: Mathematica 15.0.1 (tests/fixtures/hypergeom/reference.json, 341 points, 50 digits).
"""

PLANNER_ALG = """
- Planner (HG-07): representation graph and cost model after HGE-1 §10; Arb first where it applies (F. Johansson,
  ACM TOMS 45 (2019)); stable recurrence directions by Poincare-Perron analysis, Olver's algorithm
  (F. W. J. Olver, *Numerical solution of second-order linear difference equations*, J. Res. NBS 71B (1967)) and
  Miller's backward recurrence (W. Gautschi, *Computational aspects of three-term recurrence relations*, SIAM Rev. 9
  (1967)); certification by interval transfer matrices (exact coefficients, outward rounding).
- Transport and expansions: M. Mezzarobba, NumGfun (ISSAC 2010) design (cpp/holonomic); Olver's bound for Kummer U
  (DLMF 13.7.5); resonant limits as whole-combination Laurent expansions (DLMF 15.8.8, 15.8.10).
"""

COMMON = ("Values: certified balls by Arb (`evaluate(..., backend='arb')`, `evaluate_batch`), precision escalated "
          "until the requested digits hold; a terminating series (an upper parameter −n) is summed exactly as a "
          "polynomial, also when a lower parameter −m with m ≥ n would be a pole of the infinite series "
          "(Mathematica's convention). L0 folds only trivial values: z = 0 → 1 (regularized: 1/∏Γ(b), 0 at a "
          "pole) and a zero upper parameter; nothing else is expanded (`hyper_simplify` does that).")
POLE = ("The ordinary function raises `ParameterPole` (E_PARAMETER_POLE) at a lower parameter 0, −1, −2, … unless "
        "the series terminates first; the Regularized form is finite there. In batches a parameter pole is "
        "`nonfinite`.")
DERIV = ("d/dz is a closed form (contract §1: d/dz pFq = ∏a/∏b · pFq(a+1; b+1; z)); a derivative in a parameter "
         "is an unevaluated derivative head (HG4 computes them). `series` in z: the coefficients at z = 0, Taylor "
         "coefficients from d/dz at other regular points; branch points and cut points are refused (germs: HG3).")
SURF = ("Mathematica `{m}`; LaTeX {tex}; FacetIR, CBOR and scripts use the native name; the converter maps the "
        "Mathematica name and mathematica/WolfSymb.wl defines `W{m0}`.")


def head(name, usage, details, basic, scope=(), props=(), issues=(), ws="", mma="", tex="", conventions=(),
         errors=None, aliases=()):
    ex = {"Basic examples": list(basic)}
    if scope:
        ex["Scope"] = list(scope)
    if props:
        ex["Properties and relations"] = list(props)
    if issues:
        ex["Possible issues"] = list(issues)
    if ws:
        ex["Scripts"] = ["%ws\n" + ws]
    m0 = mma.split("[")[0]
    return entry(name, usage, module="wolfsymb", details=list(details) + [SURF.format(m=mma, m0=m0, tex=tex)],
                 setup=SETUP, examples=ex, algorithms=ARB, conventions=list(conventions),
                 errors=errors or {"E_PARAMETER_POLE": "a lower parameter at a pole of the ordinary function"},
                 aliases=list(aliases), related=["hyper", "hyper_eval", "hyper_simplify"], guides=G,
                 trust="certified (Arb balls); 341 points agree with Mathematica 15 to >= 45 digits")


ENTRIES = [
    head("hypergeometric0F1",
         [("hypergeometric0F1(b, z)", "the confluent hypergeometric limit function ₀F₁(; b; z) = Σ zᵏ/((b)ₖ k!).")],
         ["Entire in z; 0F1(; ν+1; −z²/4) = Γ(ν+1) (z/2)^(−ν) J_ν(z) (hyper_simplify writes the Bessel form).",
          COMMON, POLE, DERIV],
         ["hypergeometric0F1(b, 0)", "evaluate(hypergeometric0F1(Fraction(1, 3), 2), backend='arb', digits=25)",
          "diff(hypergeometric0F1(b, x), x)", "series(hypergeometric0F1(b, x), x, 0, 2)"],
         scope=["hyper_simplify(hypergeometric0F1(b, -x**2/4))"],
         issues=["# raises: a lower parameter at a pole: ParameterPole (the regularized form is finite)\n"
                 "evaluate(hypergeometric0F1(-2, Fraction(1, 3)), backend='arb')"],
         ws="hypergeometric0F1(b, 0)\nN(hypergeometric0F1(1/3, 2), 15)", mma="Hypergeometric0F1[b, z]",
         tex="₀F₁(; b; z)"),
    head("hypergeometric0F1Regularized",
         [("hypergeometric0F1Regularized(b, z)", "₀F₁(; b; z)/Γ(b), entire in b and z.")],
         ["At b = −n: z^(n+1)/(n+1)! ₀F₁(; n+2; z) (the first terms vanish).", COMMON, DERIV],
         ["hypergeometric0F1Regularized(-2, 0)", "evaluate(hypergeometric0F1Regularized(-2, 3), backend='arb', digits=20)",
          "diff(hypergeometric0F1Regularized(b, x), x)"],
         ws="N(hypergeometric0F1Regularized(-2, 3), 15)", mma="Hypergeometric0F1Regularized[b, z]",
         tex="₀F̃₁(; b; z)", errors={}),
    head("hypergeometric1F1",
         [("hypergeometric1F1(a, b, z)", "Kummer's confluent hypergeometric function M(a, b, z) = ₁F₁(a; b; z).")],
         ["Entire in z. Kummer's ODE z F'' + (b − z) F' − a F = 0.", COMMON, POLE, DERIV,
          "hyper_simplify: 1F1(a; a; z) = exp(z), 1F1(1/2; 3/2; −z²) = √π erf(z)/(2z), 1F1(a; 2a; z) through I_{a−1/2}, "
          "1F1(a; a+1; −z) through the incomplete gamma function (Γ(a, z) = z^a E_{1−a}(z))."],
         ["evaluate(hypergeometric1F1(Fraction(1, 3), Fraction(2, 5), -7), backend='arb', digits=25)",
          "diff(hypergeometric1F1(a, b, x), x)", "hyper_simplify(hypergeometric1F1(Fraction(1, 2), Fraction(3, 2), -x**2))"],
         scope=["evaluate(hypergeometric1F1(85, 146, 23), backend='arb', digits=30)",
                "hypergeometric1F1(-2, -5, x), hyper_simplify(hypergeometric1F1(-2, -5, x))"],
         issues=["# raises: terminating before the pole: a polynomial; a pole before termination raises\n"
                 "evaluate(hypergeometric1F1(-5, -3, Fraction(1, 2)), backend='arb')"],
         ws="N(hypergeometric1F1(1/3, 2/5, -7), 15)\ndiff[x](hypergeometric1F1(a, b, x))",
         mma="Hypergeometric1F1[a, b, z]", tex="₁F₁(a; b; z)"),
    head("hypergeometric1F1Regularized",
         [("hypergeometric1F1Regularized(a, b, z)", "₁F₁(a; b; z)/Γ(b), entire in a, b and z.")],
         [COMMON, DERIV],
         ["evaluate(hypergeometric1F1Regularized(Fraction(1, 3), -2, 5), backend='arb', digits=20)",
          "diff(hypergeometric1F1Regularized(a, b, x), x)", "series(hypergeometric1F1Regularized(a, -1, x), x, 0, 3)"],
         ws="N(hypergeometric1F1Regularized(1/3, -2, 5), 15)", mma="Hypergeometric1F1Regularized[a, b, z]",
         tex="₁F̃₁(a; b; z)", errors={}),
    head("hypergeometricU",
         [("hypergeometricU(a, b, z)", "Tricomi's confluent hypergeometric function U(a, b, z), the solution of "
                                       "Kummer's ODE with U ~ z^(−a) at infinity.")],
         ["Principal branch with the cut z ∈ (−∞, 0], continuous from above on it (as Mathematica). Entire in a, b "
          "(no parameter poles). U(a, b, 0) = Γ(1 − b)/Γ(a − b + 1) for Re(b) < 1, infinite otherwise. L0: U(0, b, z) = 1.",
          "d/dz U = −a U(a+1, b+1, z); no series at the branch point z = 0.",
          "hyper_simplify: U(a, a+1, z) = z^(−a), U(1/2, 1/2, z) = √π e^z erfc(√z), U(a, 2a, z) through K_{a−1/2}."],
         ["evaluate(hypergeometricU(Fraction(1, 3), Fraction(2, 5), 7), backend='arb', digits=25)",
          "evaluate(hypergeometricU(Fraction(1, 3), Fraction(2, 5), -7), backend='arb', digits=25)",
          "diff(hypergeometricU(a, b, x), x)"],
         scope=["hyper_simplify(hypergeometricU(a, a + 1, x))", "evaluate(hypergeometricU(Fraction(1, 3), Fraction(1, 2), 0), backend='arb')"],
         ws="N(hypergeometricU(1, 2, 3), 15)\ndiff[x](hypergeometricU(a, b, x))", mma="HypergeometricU[a, b, z]",
         tex="U(a, b, z)", errors={}),
    head("hypergeometric2F1",
         [("hypergeometric2F1(a, b, c, z)", "Gauss's hypergeometric function ₂F₁(a, b; c; z) = Σ (a)ₖ(b)ₖ/(c)ₖ zᵏ/k!.")],
         ["Principal branch: the cut z ∈ (1, ∞), continuous from below (as Mathematica and DLMF): the value at z = 3 "
          "is the limit from Im z < 0. Arb's continuation (transformations z ↦ 1−z, 1/z, 1/(1−z), z/(z−1) and "
          "corner cases) with the exact-integer-difference flags (a−b, c−a, c−b, a+b−c integer) when the "
          "differences are exact integers.",
          "z = 1: Gauss's sum when Re(c − a − b) > 0; otherwise the series diverges (no finite value).",
          COMMON, POLE, DERIV,
          "hyper_simplify: elementary (log, atan, asin, (1−z)^(−a)), elliptic K, E (parameter m), Gauss at z = 1, "
          "Kummer at z = −1, Gauss's second and Bailey's theorems at z = 1/2."],
         ["hypergeometric2F1(a, b, c, 0)", "evaluate(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(1, 5), 3), backend='arb', digits=30)",
          "diff(hypergeometric2F1(a, b, c, x), x)", "series(hypergeometric2F1(a, b, c, x), x, 0, 2)"],
         scope=["evaluate(hypergeometric2F1(Fraction(1, 2), Fraction(1, 2), 2, 1), backend='arb', digits=20)",
                "evaluate(hypergeometric2F1(Fraction(1, 3), Fraction(4, 3), Fraction(7, 3), 2 + I), backend='arb', digits=20)",
                "evaluate(hypergeometric2F1(-2, Fraction(1, 3), -5, Fraction(3, 2)), backend='arb', digits=15)",
                "to_mathematica(hypergeometric2F1(a, b, c, x)), latex(hypergeometric2F1(a, b, c, x))"],
         props=["hyper_simplify(hypergeometric2F1(1, 1, 2, x))",
                "hyper_simplify(hypergeometric2F1(Fraction(1, 2), Fraction(1, 2), 1, x))"],
         issues=["# raises: a genuine pole: c = -5 is reached before the series terminates (a = -6)\n"
                 "evaluate(hypergeometric2F1(-6, Fraction(1, 3), -5, Fraction(1, 2)), backend='arb')"],
         ws="N(hypergeometric2F1(1/2, 1/2, 1, 1/3), 20)\ndiff[x](hypergeometric2F1(a, b, c, x))",
         mma="Hypergeometric2F1[a, b, c, z]", tex="₂F₁(a, b; c; z)",
         conventions=["cut z in (1, inf), continuous from below", "Mathematica's argument order (a, b, c, z)"]),
    head("hypergeometric2F1Regularized",
         [("hypergeometric2F1Regularized(a, b, c, z)", "₂F₁(a, b; c; z)/Γ(c), entire in a, b and c.")],
         ["At c = −m: (a)_{m+1}(b)_{m+1} z^(m+1)/(m+1)! ₂F₁(a+m+1, b+m+1; m+2; z); 0 when an upper parameter terminates "
          "the series first. Same cut as 2F1.", COMMON, DERIV],
         ["hypergeometric2F1Regularized(a, b, -2, 0)", "evaluate(hypergeometric2F1Regularized(1, Fraction(1, 3), -2, Fraction(1, 2)), backend='arb', digits=20)",
          "hyper_simplify(hypergeometric2F1Regularized(1, 1, 0, x))"],
         ws="N(hypergeometric2F1Regularized(1, 1/3, -2, 1/2), 15)", mma="Hypergeometric2F1Regularized[a, b, c, z]",
         tex="₂F̃₁(a, b; c; z)", errors={}),
    head("hypergeometricPFQ",
         [("hypergeometricPFQ(a_list, b_list, z)", "the generalized hypergeometric function ₚF_q(a₁…aₚ; b₁…b_q; z) "
                                                    "= Σ ∏(aᵢ)ₖ/∏(bⱼ)ₖ zᵏ/k!.")],
         ["Stored as the reserved variadic head hypergeometricPFQ(p, q, a₁…aₚ, b₁…b_q, z) (version 1 of the head in "
          "CBOR and FacetIR); (p, q) = (0, 1), (1, 1), (2, 1) normalise to the fixed heads. Printed in Mathematica "
          "as HypergeometricPFQ[{a…}, {b…}, z].",
          "Values by `evaluate(..., backend='arb')`: p ≤ q entire (acb_hypgeom_pfq); p = q + 1 for |z| < 1 (and "
          "1F0 = (1 − z)^(−a) everywhere). `evaluate` raises `NoCertifiedMethod` for q+1Fq at |z| ≥ 1 (its message "
          "still says the continuation is not available): `hyper_eval` evaluates there, by certified ODE transport, "
          "the convergent expansion at infinity or the value at z = 1 (hypergeom.pfq_near_one). Non-terminating "
          "p > q + 1 series have no value without a stated summation (`hyper_eval(..., summation='mb')`).",
          COMMON, POLE,
          "d/dz in closed form; a derivative in a parameter is the node hypergeometricPFQDerivative "
          "(hypergeom.pfq_derivative_node). Series in z at 0."],
         ["hypergeometricPFQ([1, 2, 3], [4, 5], x)", "hypergeometricPFQ([a, b], [c], x)",
          "evaluate(hypergeometricPFQ([1, 2, 3], [Fraction(5, 2), Fraction(7, 2)], Fraction(1, 3)), backend='arb', digits=25)",
          "diff(hypergeometricPFQ([1, a, 2], [b, 3], x), x)"],
         scope=["to_mathematica(hypergeometricPFQ([1, 2, 3], [4, 5], x))", "series(hypergeometricPFQ([1, 2, 3], [4, 5], x), x, 0, 2)",
                "evaluate(hypergeometricPFQ([-2, 1, 1], [], 5), backend='arb')"],
         issues=["# raises: plain evaluate stops at |z| >= 1 for 3F2 ...\n"
                 "evaluate(hypergeometricPFQ([1, 2, 3], [4, 5], 2), backend='arb')",
                 "# ... hyper_eval continues it (certified transport or the expansion at infinity)\n"
                 "r = hyper_eval(hypergeometricPFQ([1, 2, 3], [4, 5], 2), digits=15)\nr.value, r.method"],
         ws="hypergeometricPFQ({1, 2, 3}, {4, 5}, x)\nN(hypergeometricPFQ({1, 2, 3}, {5/2, 7/2}, 1/3), 15)",
         mma="HypergeometricPFQ[{a..}, {b..}, z]", tex="ₚF_q(a; b; z)", aliases=["HypergeometricPFQ"],
         errors={"E_PARAMETER_POLE": "a lower parameter at a pole of the ordinary function",
                 "E_NO_CERTIFIED_METHOD": "evaluate of q+1Fq with |z| >= 1 (use hyper_eval), or a divergent p > q + 1 "
                                          "series without a summation"}),
    head("hypergeometricPFQRegularized",
         [("hypergeometricPFQRegularized(a_list, b_list, z)", "ₚF_q(a; b; z)/∏Γ(bⱼ), finite at the lower-parameter poles.")],
         ["With lower poles −mⱼ the series starts at K = max mⱼ + 1: z^K ∏(a)_K/(K! ∏Γ(b+K)) times a (p+1)F(q+1). Same "
          "layout and limits as hypergeometricPFQ.", COMMON],
         ["evaluate(hypergeometricPFQRegularized([1, 2, 3], [4, -1], Fraction(1, 2)), backend='arb', digits=20)",
          "hypergeometricPFQRegularized([a], [b, c], 0)"],
         ws="N(hypergeometricPFQRegularized({1, 2, 3}, {4, -1}, 1/2), 15)",
         mma="HypergeometricPFQRegularized[{a..}, {b..}, z]", tex="ₚF̃_q(a; b; z)",
         aliases=["HypergeometricPFQRegularized"], errors={"E_NO_CERTIFIED_METHOD": "as hypergeometricPFQ"}),
    entry("hyper", [("hyper(a_list, b_list, z)", "the hypergeometric function pFq(a; b; z) as a head (0F1, 1F1, 2F1 or "
                                                  "hypergeometricPFQ)."),
                    ("hyper(a_list, b_list, z, regularized=True)", "the regularized form pFq/∏Γ(b).")],
          module="wolfsymb", impl="wolfsymb.hypergeom.hyper",
          summary="Builds the hypergeometric head for given upper and lower parameters.",
          returns="An expression: the head (L0 folds only z = 0 and a zero upper parameter).",
          details=["The entry point of the hypergeometric engine (`wolfsymb.hypergeom`); nothing is expanded or "
                   "evaluated. The ordinary function at a lower-parameter pole is a valid expression; it raises "
                   "`ParameterPole` only when evaluated."],
          options={"regularized": {"type": "bool", "default": False, "doc": "the regularized function pFq / prod Gamma(b_j)"}},
          setup=SETUP,
          examples={"Basic examples": ["hyper([a, b], [c], x)", "hyper([1, 2, 3], [4, 5], x)", "hyper([], [], x)"],
                    "Options": ["hyper([1, 1], [0], x, regularized=True)"],
                    "Scripts": ["%ws\nhyper({1, 1}, {2}, x)\nhyper({1, 1}, {0}, x, true)"]},
          related=["hyper_eval", "hyper_simplify", "hypergeometricPFQ"], guides=G,
          algorithms=ARB),
    entry("hyper_eval", [("hyper_eval(expr, z=None, digits=30, substitutions=None)",
                          "a HyperResult: the value (a certified ball, or the exact number), its trust label, the plan."),
                         ("hyper_eval(expr, digits=..., method=..., goal=..., allow=[...], path=..., certified=...)",
                          "the same through an explicit representation plan (hyper_plan).")],
          module="wolfsymb", impl="wolfsymb.hypergeom.hyper_eval",
          summary="Certified evaluation of hypergeometric expressions through an explainable representation planner.",
          returns="HyperResult(value, trust, plan, digits, sheet, path, warnings, enclosure, relation, method, "
                  "crosscheck); plan.explain() lists the chosen route and why every alternative was not taken; "
                  "equals_exact(v), agrees_with(other, digits), overlaps(other).",
          details=["Every head with numerical parameters is planned (hypergeom.hyper_plan): Arb directly (the default "
                   "wherever Arb has a certified method), a special-case closed form, a 2F1 transformation edge, "
                   "parameter shifts from an anchor (Euler-integral strip or a convergent anchor) with exact contiguity "
                   "coefficients and a stable recurrence direction, the ODE germ (certified Taylor transport), "
                   "asymptotic or convergent expansions (Kummer U with Olver's bound; q+1Fq at infinity), the "
                   "combined resonant limit (2F1 near z = 1 or infinity with integer exponent differences), the value "
                   "of q+1Fq at z = 1 by a connection matrix. q+1Fq outside |z| < 1, which the heads cannot do, is "
                   "transported or expanded at infinity.",
                   "Trust: `symbolically_certified` when the expression folds to an exact number, "
                   "`numerically_enclosed` for a certified ball (`enclosure` is the exact ball), `heuristic` only with "
                   "certified=False (warning W_HEURISTIC). Certified mode never returns an unenclosed value: no route "
                   "raises NoCertifiedMethod; a genuine lower-parameter pole raises ParameterPole.",
                   "A path (ContinuationPath or exact points ending at z) continues the principal germ along it: the "
                   "result's `sheet` names the homotopy class. W_NEAR_SINGULAR flags a point or parameter close to a "
                   "singular locus (the precision is raised). A route that fails at run time falls back to the next "
                   "best one (plan.failures).",
                   "Linear combinations of heads are evaluated head by head and combined in ball arithmetic (one Arb "
                   "call when every head goes to Arb). `hypergeom.hyper_eval_batch` reuses cached plans (H-B17)."],
          options={"z": {"type": "number | None", "default": None, "doc": "the value of the heads' argument"},
                   "digits": {"type": "int", "default": 30, "doc": "significant digits of the ball"},
                   "substitutions": {"type": "Mapping | None", "default": None, "doc": "values of symbols, substituted first"},
                   "certified": {"type": "bool", "default": True, "doc": "False admits heuristic values (mpmath, "
                                                                         "uncertified expansions)"},
                   "path": {"type": "ContinuationPath | list | None", "default": None,
                            "doc": "continue along this path: the value on its sheet"},
                   "method": {"type": "str", "default": "auto", "doc": "force a route: arb_direct ('flint'), "
                              "special_case, transformation, parameter_shifts, transport ('ode'), asymptotic, "
                              "resonant_limit, connection_value, mpmath"},
                   "goal": {"type": "str", "default": "certified", "doc": "certified, fast_float, continuation, "
                                                                          "symbolic_relation"},
                   "allow": {"type": "list | None", "default": None, "doc": "restrict the routes"},
                   "anchor": {"type": "str | tuple | dict", "default": "auto", "doc": "parameter shifts: "
                              "'euler_integral', 'convergent', or an explicit anchor shift"},
                   "plan": {"type": "Plan | None", "default": None, "doc": "replay a recorded plan"},
                   "cache": {"type": "bool", "default": False, "doc": "reuse the method of a cached plan with the "
                                                                      "same signature"},
                   "crosscheck": {"type": "bool", "default": False, "doc": "independent checks (Euler quadrature of "
                                  "an anchor, the symbolic certificate, the resonant formula)"}},
          errors={"E_PARAMETER_POLE": "a pole of the ordinary function",
                  "E_NO_CERTIFIED_METHOD": "no route delivers an enclosure (or every route failed)"},
          setup=SETUP,
          examples={"Basic examples": ["res = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(1, 5), x), z=3)\nres.value, res.trust, res.method",
                                       "print(hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(4, 3), Fraction(1, 5), Fraction(1, 2))).plan.explain())"],
                    "Scope": ["# 3F2 outside the unit disk: the heads have no certified method, the planner transports the ODE germ\n"
                              "r = hyper_eval(hyper([Fraction(11, 6), Fraction(-5, 2), Fraction(1, 2)], [3, Fraction(2, 5)], Fraction(-1, 3) + I))\n"
                              "r.value, r.method",
                              "hyper_eval(hyper([Fraction(1, 3), Fraction(1, 2), Fraction(1, 4)], [Fraction(3, 2), Fraction(7, 4)], 1), digits=40).method",
                              "# HGE §5.3: outside the Euler strip, from an Euler anchor by exact contiguity relations\n"
                              "F = hypergeometric2F1(Fraction(1, 3), Fraction(-7, 3), Fraction(-1, 4), Fraction(1, 3))\n"
                              "hyper_eval(F, method='parameter_shifts', anchor='euler_integral', digits=80).agrees_with(hyper_eval(F, method='flint', digits=100), 78)",
                              "# another sheet: one loop around z = 1\n"
                              "loop = [Fraction(1, 2), Fraction(1, 2) + I, 2 + I, Fraction(5, 2), 2 - I, Fraction(1, 2) - I, Fraction(1, 2)]\n"
                              "r = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)), path=loop)\n"
                              "r.value, r.sheet"],
                    "Options": ["hyper_eval(hyper([1, 1], [0], x, regularized=True), z=0, digits=80).equals_exact(0)",
                                "# convention: 'principal' (default) or 'mathematica' (Appell heads whose sheet differs)\n"
                                "hyper_eval(appellF1(Fraction(1, 3), Fraction(1, 2), Fraction(2, 7), Fraction(5, 4), -2, "
                                "Fraction(-3, 2)), digits=15, convention='principal').value",
                                "hyper_eval(hyper([a, 1], [2], x), substitutions={a: 1, x: Fraction(1, 2)}, digits=20).value",
                                "r = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), goal='symbolic_relation')\n"
                                "r.method, r.relation",
                                "r = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)), method='mpmath', certified=False)\n"
                                "r.trust, r.warnings",
                                "F = hypergeometric2F1(Fraction(1, 3), Fraction(-7, 3), Fraction(-1, 4), Fraction(1, 3))\n"
                                "r = hyper_eval(F, method='parameter_shifts', anchor=(0, 3, 2), digits=40, crosscheck=True)\n"
                                "r.crosscheck",
                                "hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), allow=['transformation', 'transport']).method",
                                "from wolfsymb.hypergeom import hyper_plan\n"
                                "p = hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), digits=25)\n"
                                "hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), plan=p).method",
                                "[hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + Fraction(k, 10)), cache=True).plan.cached for k in range(3)]"],
                    "Possible issues": ["# raises: the ordinary function at a pole raises; the regularized one is finite\n"
                                        "hyper_eval(hypergeometric2F1(1, 1, 0, x), z=Fraction(1, 2))",
                                        "# raises: a divergent 2F0 has no value without a summation prescription (NoCertifiedMethod)\n"
                                        "hyper_eval(hyper([Fraction(1, 3), Fraction(1, 2)], [], Fraction(1, 10)))"],
                    "Scripts": ["%ws\nhyperEval(hyper({1/2, 1/2}, {1}, 1/3), 20)"]},
          aliases=["hyperEval"], related=["hyper", "evaluate", "hyper_simplify", "hypergeom.hyper_plan"], guides=G,
          algorithms=ARB + PLANNER_ALG,
          trust="numerically_enclosed: certified balls (every route); symbolically_certified: exact L0 values; "
                "heuristic only with certified=False; 341 Mathematica points agree to >= 48 digits through method='auto'"),
    entry("hypergeom.hyper_plan",
          [("hyper_plan(F, digits=30, method='auto', goal='certified', allow=None, certified=True, path=None, anchor='auto')",
            "the evaluation plan of one hypergeometric head: the chosen route, its nodes and the rejected alternatives.")],
          module="wolfsymb.hypergeom",
          summary="The representation planner (HGE §10): an explicit graph of legal representations with costs, trust "
                  "and reasons.",
          returns="Plan: method, nodes, edges, estimated_cost (us), predicted_condition, trust, status, anchor, "
                  "anchor_shift, direction, avoids_parameter_poles, no_unhandled_singular_step, anchor_satisfies(cond), "
                  "explain(), execute(digits), replay(), to_dict(), candidates (with status and reason).",
          details=["Edges: arb_direct, special_case, transformation (2F1, DLMF 15.8), parameter_shifts (an anchor in the "
                   "Euler-integral strip Re(c) > Re(b) > 0 - Re(a) > 0 for U - or a convergent/explicit anchor; exact "
                   "rational contiguity coefficients along a lattice path avoiding the singular divisors; long shifts "
                   "in one direction by the three-term recurrence with a Poincare-Perron stability analysis: forward, "
                   "or Olver/Miller for a minimal solution), transport (certified ODE germ along the principal or the "
                   "given path), asymptotic (U: DLMF 13.7.3 with Olver's bound; q+1Fq: the convergent expansion at "
                   "infinity), resonant_limit, connection_value (q+1Fq at z = 1), mpmath (heuristic).",
                   "Each candidate carries its identity, assumptions, branch action, predicted cost (a deterministic "
                   "model in microseconds, calibrated against measurements) and digits lost, and the trust it delivers. "
                   "Score = cost x trust penalty x (1 + digits lost / digits) x goal factor; candidates whose cheap lower "
                   "bound exceeds the best score are not refined (status 'pruned'). Plan decision 2 (Arb first) is a "
                   "consequence of the costs, not a special case.",
                   "Certified propagation: anchors are Arb balls; exact reductions multiply them by exact rational "
                   "coefficients; the three-term recurrence runs as an interval transfer-matrix product (integer "
                   "fixed point for real data) at a precision raised by the predicted loss; the Olver value must lie "
                   "in that enclosure. `direction` is one of forward, backward_miller, olver, boundary_value, fallback.",
                   "The principal germ of Kummer U at large |z| is Arb's value: transport of the recessive solution is "
                   "rejected with the predicted loss in explain(). Plans are deterministic functions of the input and "
                   "the options; cache=True reuses the method of a plan with the same signature (region, integer-"
                   "difference flags, options)."],
          options={"digits": {"type": "int", "default": 30, "doc": "target digits"},
                   "method": {"type": "str", "default": "auto", "doc": "force one edge (aliases: flint/arb, ode, "
                                                                       "contiguous, limit, ...)"},
                   "goal": {"type": "str", "default": "certified", "doc": "certified | fast_float | continuation | "
                                                                          "symbolic_relation"},
                   "allow": {"type": "list | None", "default": None, "doc": "restrict the edges"},
                   "certified": {"type": "bool", "default": True, "doc": "False admits heuristic edges"},
                   "path": {"type": "ContinuationPath | None", "default": None, "doc": "the sheet (transport only)"},
                   "anchor": {"type": "str | tuple | dict | RecurrenceCase", "default": "auto",
                              "doc": "parameter-shift anchor: 'euler_integral', 'convergent', a shift vector/dict"},
                   "cache": {"type": "bool", "default": False, "doc": "reuse cached plans"}},
          errors={"E_PARAMETER_POLE": "a genuine lower-parameter pole of the ordinary function"},
          setup=SETUP + "from wolfsymb.hypergeom import hyper_plan, recurrent_hypergeom_case, hyper_eval_batch\n"
                        "from wolfsymb.hypergeom.planner import parameter_ladder\n",
          examples={"Basic examples": ["print(hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I)).explain())",
                                       "p = hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(-7, 3), Fraction(-1, 4), Fraction(1, 3)),\n"
                                       "               method='parameter_shifts', anchor='euler_integral', digits=80)\n"
                                       "p.anchor, p.anchor_satisfies('Re(c) > Re(b) > 0'), p.avoids_parameter_poles, p.direction"],
                    "Scope": ["# HGE §12.5: a minimal solution needs a backward method\n"
                              "p = hyper_plan(recurrent_hypergeom_case('minimal_solution'), method='parameter_shifts', digits=50)\n"
                              "p.direction, p.predicted_condition > 1e100, p.execute().value",
                              "# U at large |z|: Arb, with the reason transport is rejected\n"
                              "p = hyper_plan(hypergeometricU(Fraction(1, 3), Fraction(1, 2), 200))\n"
                              "p.method, next(c for c in p.candidates if c.method == 'transport').reason.split(': ', 1)[1][:105]",
                              "# 3F2 at large |z|: the convergent expansion at infinity is cheaper than transport\n"
                              "hyper_plan(hyper([Fraction(11, 6), Fraction(-5, 2), Fraction(1, 2)], [3, Fraction(2, 5)], 50 + 50 * I)).method",
                              "# where a recurrence beats Arb: a whole parameter ladder in one interval pass\n"
                              "L = parameter_ladder(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)), (1, 0, 0), 200, digits=40)\n"
                              "L['method'], len(L['values'])"],
                    "Options": ["# Mathematica's AppellF3 rule outside the unit bidisk (x > 1, y > 0: four F2(1/x, 1/y) terms)\n"
                                "hyper_plan(appellF3(Fraction(1, 3), Fraction(1, 2), Fraction(1, 4), Fraction(1, 5), "
                                "Fraction(5, 4), Fraction(7, 2), Fraction(1, 4)), convention='mathematica').method",
                                "hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(17, 6), Fraction(99, 100)),\n"
                                "           allow=['transformation', 'resonant_limit', 'transport']).method",
                                "hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + I), goal='symbolic_relation').method",
                                "hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), x), z=Fraction(1, 2), certified=False, method='mpmath').method",
                                "hyper_plan(hypergeometric2F1(a, Fraction(1, 2), Fraction(3, 4), x), substitutions={a: Fraction(1, 3), x: 2 + I}).method",
                                "loop = [Fraction(1, 2), Fraction(1, 2) + I, 2 + I, Fraction(5, 2), 2 - I, Fraction(1, 2) - I, Fraction(1, 2)]\n"
                                "hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1, 2)), path=loop).method",
                                "[hyper_plan(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), 3 + Fraction(k, 10)), cache=True).cached for k in range(3)]",
                                "rs = hyper_eval_batch([hypergeometric2F1(Fraction(1, 3) + Fraction(k, 100), Fraction(1, 2), Fraction(3, 4), 3) for k in range(20)])\n"
                                "sum(r.plan.cached for r in rs)"],
                    "Possible issues": ["# raises: a genuine pole is not planned around\n"
                                        "hyper_plan(hypergeometric2F1(1, 1, 0, Fraction(1, 2)))"]},
          related=["hyper_eval", "hypergeom.hyper_shift_reduce", "hypergeom.propagate_recurrence", "hypergeom.hyper_germ",
                   "hypergeom.hyper_asymptotic", "hypergeom.hyper_parameter_limit"], guides=G,
          algorithms=PLANNER_ALG,
          trust="every route returns a certified enclosure (or raises); routes cross-checked on the 341-point "
                "Mathematica corpus (transport, transformation, asymptotic, resonant limits each >= 48 digits)"),
    entry("hyper_simplify", [("hyper_simplify(expr)", "expr with hypergeometric heads replaced by closed forms where a "
                                                      "special case applies and its precondition is decided."),
                             ("hyper_simplify(expr, explain=True)", "(expr, [(head, rules), ...]).")],
          module="wolfsymb", impl="wolfsymb.hypergeom.hyper_simplify",
          summary="Special cases of hypergeometric functions with checked preconditions.",
          returns="An expression (or a pair with explain=True).",
          details=["Rules (wolfsymb.hypergeom.special.RULES): cancellation of equal upper and lower parameters (not "
                   "for a non-positive integer pair); terminating series as polynomials (degree ≤ max_degree); 0F0 = exp, "
                   "1F0 = (1 − z)^(−a); 2F1(1, 1; 2; z) = −log(1 − z)/z; 2F1(1/2, 1; 3/2; z) (atan/atanh); 2F1(1/2, 1/2; 3/2; z) "
                   "(asin/asinh); 1F1(1; 2; z); Bessel J, I, K forms of 0F1, 1F1(a; 2a; z), U(a, 2a, z); erf/erfi and "
                   "the incomplete gamma function; 2F1 = 2K(m)/π and 2E(m)/π in the parameter m; U(a, a+1, z) = z^(−a); "
                   "Gauss's sum at z = 1 (only when Re(c − a − b) > 0 is decided), Kummer's theorem at z = −1 (c = 1 + a − b), "
                   "Gauss's second and Bailey's theorems at z = 1/2; the regularized function at a lower pole as the "
                   "shifted series when that has a closed form.",
                   "A rule never fires outside its precondition: an undecided sign, a lower pole of the ordinary function "
                   "or a symbolic parameter where a number is needed leaves the head as it is. The closed forms agree "
                   "with the heads on the principal branches, also on the cuts (each rule is checked numerically in "
                   "tests/unit/test_hypergeom_special.py)."],
          options={"max_degree": {"type": "int", "default": 200, "doc": "largest degree of a terminating series to expand"},
                   "explain": {"type": "bool", "default": False, "doc": "also return the rules applied per head"}},
          setup=SETUP,
          examples={"Basic examples": ["hyper_simplify(hyper([-2, b], [c], x))",
                                       "hyper_simplify(hyper([Fraction(1, 2), Fraction(1, 2)], [2], 1))",
                                       "hyper_simplify(hyper([Fraction(1, 2), Fraction(1, 2)], [1], Fraction(1, 3)))"],
                    "Scope": ["hyper_simplify(hyper([1, 1], [2], x) + log(1 - x)/x)",
                              "hyper_simplify(hyper([Fraction(1, 2), 1], [Fraction(3, 2)], -x**2))",
                              "hyper_simplify(hyper([a, b], [1 + a - b], -1))",
                              "hyper_simplify(hypergeometricU(Fraction(1, 2), Fraction(1, 2), x))"],
                    "Options": ["hyper_simplify(hyper([-30, b], [c], x), max_degree=10)",
                                "hyper_simplify(hyper([a, b], [b], x) + hyper([], [], x), explain=True)"],
                    "Possible issues": ["# Gauss's sum needs Re(c - a - b) > 0: here it is not decided, the head stays\n"
                                        "hyper_simplify(hyper([a, b], [c], 1))"],
                    "Scripts": ["%ws\nhyperSimplify(hyper({1, 1}, {2}, x))\nhyperSimplify(hyper({-2, b}, {c}, x))"]},
          aliases=["hyperSimplify"], related=["hyper", "hyper_eval", "simplify"], guides=G, algorithms=ARB,
          trust="exact rewriting with decided preconditions; each rule cross-checked numerically in the tests"),
]

# ---------------------------------------------------------------------------------------------- Appell heads
APPELL_SETUP = SETUP + "y, b1, b2, c1, c2 = symbols('y b1 b2 c1 c2')\nR = Fraction\n"
APPELL_ALG = """
- Values: the double series with a rigorous tail bound (cpp/holonomic/pfaffian.hpp horn_sum) near the origin;
  elsewhere the HG5 Pfaffian continuation (wolfsymb.hypergeom.multi: Gröbner basis in the θ-algebra, exact
  integrability check, certified Taylor transport with majorant bounds; M. Mezzarobba's NumGfun design) along the
  radial path, called by the C++ evaluator through the numeric hook of wolfsymb.hypergeom.appell.
- Identities: DLMF 16.13 (definitions, derivatives), 16.16 (reductions; Bailey's F4 product 16.16.6).
- Oracle: Mathematica 15.0.1 (tests/fixtures/hypergeom/appell.json: 47/53/47/50 agreeing points for F1/F2/F3/F4 at
  >= 28 digits; the disagreements are documented: Mathematica inaccurate (F1, 5 points, 9-26 digits), Mathematica's
  AppellF3 on another sheet outside the unit bidisk (15 real points; Euler-integral quadratures confirm WolfSymb),
  Mathematica unevaluated (F4 outside its series region)).
"""
APPELL_COMMON = [
    "Principal value: the continuation of the double series along the radial path s (x, y), 0 < s <= 1 (the "
    "Mittag-Leffler star of the origin). On a cut (a real point whose radial path meets the singular locus) the "
    "value is the limit from below (Im x, Im y -> 0-), as Mathematica's AppellF1 and Hypergeometric2F1; a non-real "
    "point whose radial path meets the locus raises BranchRequired (give a path to hyper_eval).",
    "evaluate(..., backend='arb'): the double series (certified tail) when G max(|x|, |y|) <= 3/4 (G = 1 for F1, "
    "F3; 2 for F2; 4 for F4), otherwise the certified Pfaffian continuation (exact Gaussian-rational arguments); "
    "hyper_eval/hyper_plan explain the route (special_case, appell_series, pfaffian_transport, mpmath).",
    "d/dx, d/dy are the Appell derivative formulas (a parameter raised by one); derivatives in the parameters are "
    "derivative heads. hyper_simplify reduces to 2F1 where an identity holds on the whole principal sheet "
    "(hypergeom.appell.RULES). Mathematica `AppellFk[...]` both ways, LaTeX F_k(...), FacetIR/CBOR/scripts "
    "use the native name."]


def appell(name, usage, details, basic, scope=(), props=(), issues=(), ws="", tex=""):
    ex = {"Basic examples": list(basic)}
    if scope:
        ex["Scope"] = list(scope)
    if props:
        ex["Properties and relations"] = list(props)
    if issues:
        ex["Possible issues"] = list(issues)
    if ws:
        ex["Scripts"] = ["%ws\n" + ws]
    return entry(name, usage, module="wolfsymb", details=list(details) + APPELL_COMMON, setup=APPELL_SETUP,
                 examples=ex, algorithms=APPELL_ALG,
                 errors={"E_BRANCH_REQUIRED": "a non-real point whose radial path meets the singular locus",
                         "E_PARAMETER_POLE": "a lower parameter at a non-positive integer",
                         "E_NO_CERTIFIED_METHOD": "symbolic or non-rational arguments outside the series region, a "
                                                  "point on a singular component not through the origin"},
                 related=["hyper_eval", "hyper_simplify", "hypergeom.multi_eval", "hypergeometric2F1"],
                 guides=G + ["hypergeometric-multivariate"],
                 trust="certified balls (double series or Pfaffian transport); Mathematica 15 comparison at >= 40 "
                       "points per head")


ENTRIES += [
    appell("appellF1", [("appellF1(a, b1, b2, c, x, y)", "Appell's F1(a; b1, b2; c; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/"
                                                          "((c)_{m+n} m! n!) x^m y^n (Mathematica AppellF1).")],
           ["Singular locus x y (x − 1)(y − 1)(x − y) = 0; the principal sheet is (C ∖ [1, ∞))² with the cuts "
            "approached from below. Reductions: F1(x, 0) = 2F1(a, b1; c; x), F1(x, x) = 2F1(a, b1 + b2; c; x), "
            "F1(a; b1, b2; a; x, y) = (1 − x)^(−b1) (1 − y)^(−b2)."],
           ["appellF1(a, b1, b2, c, 0, 0)", "diff(appellF1(a, b1, b2, c, x, y), x)",
            "evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), R(1, 10), R(1, 20)), backend='arb', digits=30)",
            "evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2)), backend='arb', digits=30)"],
           scope=["# on the cut x > 1: the limit from below, as Mathematica\n"
                  "evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), 2, R(1, 2)), backend='arb', digits=20)",
                  "print(hyper_eval(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2)), digits=20).explain())",
                  "to_mathematica(appellF1(a, b1, b2, c, x, y)), latex(appellF1(a, b1, b2, c, x, y))",
                  "from_mathematica('Derivative[0, 0, 0, 0, 1, 0][AppellF1][a, b1, b2, c, x, y]')"],
           props=["hyper_simplify(appellF1(a, b1, b2, c, x, x))", "hyper_simplify(appellF1(a, b1, b2, a, x, y))",
                  "diff(appellF1(a, b1, b2, c, x, y), a)"],
           issues=["# raises: c = -1 is a pole of the double series\n"
                   "evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), -1, R(1, 3), R(1, 4)), backend='arb')"],
           ws="appellF1(a, b1, b2, c, x, 0)\nhyperSimplify(appellF1(a, b1, b2, c, x, 0))\n"
              "N(appellF1(1/3, 1/2, 2/7, 5/4, -2, -3/2), 20)", tex="F_1"),
    appell("appellF2", [("appellF2(a, b1, b2, c1, c2, x, y)", "Appell's F2(a; b1, b2; c1, c2; x, y) = Σ (a)_{m+n}(b1)_m"
                                                              "(b2)_n/((c1)_m (c2)_n m! n!) x^m y^n (Mathematica AppellF2).")],
           ["Convergence |x| + |y| < 1; singular locus x y (x − 1)(y − 1)(x + y − 1) = 0. Reduction "
            "F2(a; b1, b2; b1, c2; x, y) = (1 − x)^(−a) 2F1(a, b2; c2; y/(1 − x)) (y/(1 − x) avoids [1, ∞) on the "
            "principal sheet)."],
           ["diff(appellF2(a, b1, b2, c1, c2, x, y), y)",
            "evaluate(appellF2(R(6, 5), R(7, 6), R(3, 2), R(-1, 2), R(-2, 7), R(-9, 4), R(-11, 6)), backend='arb', digits=20)"],
           scope=["hyper_simplify(appellF2(a, b1, b2, b1, c2, x, y))",
                  "# a real point on the cut x + y > 1: the limit from below\n"
                  "evaluate(appellF2(R(1, 3), R(1, 2), R(2, 7), R(5, 4), R(3, 5), R(3, 4), R(1, 2)), backend='arb', digits=20)"],
           issues=["# raises: a non-real point whose radial path meets x + y = 1 (BranchRequired)\n"
                   "evaluate(appellF2(R(6, 5), R(7, 6), R(3, 2), R(-1, 2), R(-2, 7), 2 - I, 3 + I), backend='arb')"],
           ws="N(appellF2(6/5, 7/6, 3/2, -1/2, -2/7, -9/4, -11/6), 15)", tex="F_2"),
    appell("appellF3", [("appellF3(a1, a2, b1, b2, c, x, y)", "Appell's F3(a1, a2; b1, b2; c; x, y) = Σ (a1)_m(a2)_n"
                                                              "(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n (Mathematica AppellF3).")],
           ["Singular locus x y (x − 1)(y − 1)(x y − x − y) = 0. Mathematica's AppellF3 outside max(|x|, |y|) < 1 is "
            "often another sheet: at (2 − i, 3 + i) the radial value is Maple's −1.8122092 + 0.3425970 i, Mathematica "
            "prints −3.7786647 + 3.9434886 i (one more loop around y = 1; Bezuglov et al. 2026); on 15 of 16 real "
            "comparison points outside the unit bidisk Mathematica disagrees with both lateral limits of the radial "
            "continuation, which Euler-type integrals confirm."],
           ["evaluate(appellF3(1, R(1, 2), R(1, 3), R(1, 4), R(1, 5), 2 - I, 3 + I), backend='arb', digits=15)",
            "diff(appellF3(a, b, b1, b2, c, x, y), x)", "hyper_simplify(appellF3(a, b, b1, b2, c, 0, y))"],
           ws="N(appellF3(1, 1/2, 1/3, 1/4, 1/5, 1/3, -1/4), 15)", tex="F_3"),
    appell("appellF4", [("appellF4(a, b, c1, c2, x, y)", "Appell's F4(a, b; c1, c2; x, y) = Σ (a)_{m+n}(b)_{m+n}/"
                                                          "((c1)_m (c2)_n m! n!) x^m y^n (Mathematica AppellF4).")],
           ["Convergence √|x| + √|y| < 1; singular locus x y ((1 − x − y)² − 4 x y) = 0; real x, y > 0 with "
            "√x + √y > 1 raise BranchRequired (the radial path meets the conic). Bailey's reduction "
            "F4(a, b; c, a + b − c + 1; X(1 − Y), Y(1 − X)) = 2F1(a, b; c; X) 2F1(a, b; a + b − c + 1; Y) is applied by "
            "hyper_simplify for real rational x, y on the principal sheet."],
           ["evaluate(appellF4(R(1, 3), R(2, 5), R(3, 4), R(5, 6), R(1, 10), R(1, 20)), backend='arb', digits=25)",
            "evaluate(appellF4(R(1, 3), R(2, 5), R(3, 4), R(5, 6), -3, -2), backend='arb', digits=20)",
            "hyper_simplify(appellF4(R(1, 3), R(2, 5), R(3, 4), R(59, 60), R(-1, 2), R(1, 5)))"],
           ws="N(appellF4(1/3, 2/5, 3/4, 5/6, -3, -2), 15)", tex="F_4"),
    entry("hypergeom.pfq_derivative_node",
          [("hypergeom.pfq_derivative_node(mu, nu, a_list, b_list, z)",
            "∂^μ1/∂a1^μ1 ⋯ ∂^νq/∂bq^νq pFq(a; b; z) as the derivative node hypergeometricPFQDerivative (the fixed "
            "heads' derivative heads for 0F1, 1F1, 2F1).")],
          module="wolfsymb.hypergeom", aliases=["hypergeometricPFQDerivative"],
          summary="Parameter derivatives of pFq as a node (HG4 head, Mathematica Derivative[{μ..}, {ν..}, 0][HypergeometricPFQ]).",
          details=["Layout hypergeometricPFQDerivative(p, q, μ1..μp, ν1..νq, a1..ap, b1..bq, z) (version 1 of the head). "
                   "Values: Arb's parameter power series inside the disk (or p ≤ q); for q+1Fq with |z| ≥ 1 the planner's "
                   "parameter_derivative route (path transport of the derivative's annihilator, one parameter at a time).",
                   "Mathematica round trip: to_mathematica prints Derivative[{μ..}, {ν..}, 0][HypergeometricPFQ][{a..}, "
                   "{b..}, z]; from_mathematica reads it back (a z-order k > 0 becomes diff(node, z, k))."],
          setup=SETUP + "from wolfsymb.hypergeom import pfq_derivative_node, hyper_eval\nR = Fraction\n",
          examples={"Basic examples": ["D = pfq_derivative_node([1, 0, 0], [0, 0], [a, R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], z)\nD",
                                       "to_mathematica(D)", "from_mathematica(to_mathematica(D)) == D"],
                    "Scope": ["hyper_eval(pfq_derivative_node([1, 0, 0], [0, 0], [R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], 2), digits=20).method"],
                    "Scripts": ["%ws\nhypergeometricPFQDerivative({1, 0, 0}, {0, 0}, {a, 1/2, 1/4}, {3/2, 7/4}, z)"]},
          related=["hypergeom.hyper_parameter_derivative", "hyper_eval"],
          guides=G, trust="exact construction; values certified (Arb or transport)"),
]

# the integration's options, aliases and script examples on the engine records
for _e in ENTRIES:
    if _e.name == "hyper_eval":
        _e.options = dict(_e.options or {})
        _e.options["summation"] = {"type": "str | None", "default": None,
                                   "doc": "'mb' or 'borel': the only door to a divergent pFq (p > q + 1)"}
        _e.options["direction"] = {"type": "str | float | None", "default": None,
                                   "doc": "'above'/'below' on the Stokes line (MB), the ray angle (Borel)"}
        _e.examples.setdefault("Options", []).append(
            "hyper_eval(hyper([Fraction(1, 3), Fraction(1, 2)], [], Fraction(1, 2)), summation='mb', direction='below').method")
    if _e.name == "hypergeom.hyper_plan":
        _e.aliases = sorted(set(_e.aliases) | {"hyper_plan", "hyperPlan"})
        _e.usage = list(_e.usage) + [("hyper_plan(F, ..., summation=None, direction=None)",
                                      "a divergent pFq is planned only under an explicit summation")]
        _e.details = list(_e.details) + [
            "Edges added by the integration: unit_argument (q+1Fq, p >= 3, with 0 < |1 - z| < 1/2: the Frobenius basis "
            "at 1 with certified connection constants, asymptotics.pfq_near_one - faster than transport there), "
            "divergent_summation (p > q + 1 only with summation='mb' (certified for p = q + 2) or 'borel' "
            "(heuristic)), parameter_derivative (hypergeometricPFQDerivative and derivative heads of 0F1/1F1/2F1 at "
            "|z| >= 1: path transport of the derivative's annihilator), and the Appell graph (special_case, "
            "appell_series, pfaffian_transport, mpmath) for appellF1..F4."]
        _e.options = dict(_e.options or {})
        _e.options["summation"] = {"type": "str | None", "default": None, "doc": "'mb' or 'borel' (divergent pFq)"}
        _e.options["direction"] = {"type": "str | float | None", "default": None,
                                   "doc": "the side of the Stokes line (MB) or the Borel ray"}
        _e.examples.setdefault("Options", []).append(
            "hyper_plan(hyper([Fraction(1, 3), Fraction(1, 2)], [], Fraction(1, 2)), summation='mb', direction='above').method")
        _e.examples.setdefault("Scope", []).extend([
            "# q+1Fq next to z = 1: the Frobenius basis at 1 (unit_argument)\n"
            "hyper_plan(hyper([Fraction(1, 3), Fraction(1, 2), Fraction(1, 4)], [Fraction(3, 2), Fraction(7, 4)], Fraction(999, 1000))).method",
            "# a parameter derivative beyond the disk\n"
            "hyper_plan(substitute(diff(hyper([a, Fraction(1, 2), Fraction(1, 4)], [Fraction(3, 2), Fraction(7, 4)], 2), a), {a: Fraction(1, 3)})).method",
            "# Appell heads: their own graph\n"
            "hyper_plan(appellF4(Fraction(1, 3), Fraction(2, 5), Fraction(3, 4), Fraction(5, 6), -3, -2)).method"])
        _e.examples["Scripts"] = ["%ws\nhyperPlan(hypergeometricPFQ({1/3, 1/2, 1/4}, {3/2, 7/4}, 999/1000), 20)"]
del _e

# ---- option texts (the docstrings state several options in one paragraph; these are the per-option texts)
_CONVENTION = ("'principal' (default): the radial continuation of the series (the Mittag-Leffler star), cuts approached "
               "from below; 'mathematica': Mathematica's AppellF3 sheet where its rule is known (|x| < 1, or real "
               "x > 1, y > 0 through the four-term F3 -> F2 formula), NoCertifiedMethod elsewhere. Only Appell heads "
               "take 'mathematica'; univariate heads raise ValueError for it (they already follow Mathematica's "
               "branches).")
OPTION_TEXT = {
    "hyper_eval": {"convention": _CONVENTION},
    "hypergeom.hyper_plan": {
        "z": "the value of the head's argument, substituted before planning (None: F's own argument)",
        "substitutions": "values {symbol: number} substituted into F before planning",
        "convention": _CONVENTION},
}
for _e in ENTRIES:
    for _k, _v in OPTION_TEXT.get(_e.name, {}).items():
        _o = _e.options.get(_k)
        _e.options[_k] = dict(_o, doc=_v) if isinstance(_o, dict) else _v
del _e

# ---- result and plan objects, batches, the Appell planner (records for the remaining wolfsymb.hypergeom exports)
_HSETUP = SETUP + "from wolfsymb.hypergeom import *\nR = Fraction\n"
ENTRIES += [
    entry("hypergeom.HyperResult",
          [("HyperResult", "the result of hyper_eval: value, trust, plan, digits, sheet, path, warnings, enclosure, "
                           "relation, method, crosscheck.")],
          module="wolfsymb.hypergeom", aliases=["HyperResult", "EvalPlan"],
          summary="The result object of hyper_eval: a certified value with its trust label, route and sheet.",
          details=["`value`: a Ball (certified enclosure), or an exact Expr when the expression folds to a number; "
                   "`enclosure`: the exact complex ball behind the Ball; `digits`: the requested digits.",
                   "`trust`: 'symbolically_certified' (exact fold), 'numerically_enclosed' (certified ball) or "
                   "'heuristic' (only with certified=False; warning W_HEURISTIC). `warnings` lists message codes "
                   "(W_HEURISTIC, W_NEAR_SINGULAR).",
                   "`plan`: a hypergeom.Plan (planned heads) or an EvalPlan (exact folds, head-free expressions, "
                   "germs); both have `explain()`. `method` names the route, `sheet` is 'principal' or the sheet "
                   "of the given path, `relation` the exact identity used (goal='symbolic_relation'), `crosscheck` "
                   "the independent checks (crosscheck=True).",
                   "Comparisons: `equals_exact(v)`, `agrees_with(other, digits)` (balls agree to digits), "
                   "`overlaps(other)`."],
          setup=_HSETUP,
          examples={"Basic examples": ["r = hyper_eval(hypergeometric2F1(R(1, 3), R(1, 2), R(1, 5), z), z=3, digits=20)\n"
                                       "r.value, r.trust, r.method, r.sheet",
                                       "r.agrees_with(hyper_eval(hypergeometric2F1(R(1, 3), R(1, 2), R(1, 5), 3), digits=25), 18)",
                                       "# an exact fold: z = 0 gives 1, symbolically certified, with an EvalPlan\n"
                                       "r0 = hyper_eval(hypergeometric2F1(a, b, c, 0))\nr0.value, r0.trust, type(r0.plan).__name__"]},
          related=["hyper_eval", "hypergeom.Plan", "Ball"], guides=G,
          trust="the trust label is part of the result"),
    entry("hypergeom.Plan",
          [("Plan", "an evaluation plan from hyper_plan: the chosen route, the candidates with status and reason, "
                    "cost and condition estimates; explain(), execute(digits), replay(), to_dict().")],
          module="wolfsymb.hypergeom", aliases=["Plan"],
          summary="The plan object of the hypergeometric planner: chosen route, rejected alternatives and costs.",
          details=["`method` (the chosen edge), `nodes`/`edges` (the route), `candidates` (each with `method`, "
                   "`status` - chosen, pruned, rejected, not_applicable - and `reason`), `estimated_cost` "
                   "(microseconds, a deterministic model), `predicted_condition`, `trust`, `status` ('ok' or "
                   "'no_certified_method'), `cached` (the method came from the plan cache).",
                   "Parameter-shift plans also carry `anchor`, `anchor_shift`, `direction` (forward, backward_miller, "
                   "olver, boundary_value, fallback), `avoids_parameter_poles` and `anchor_satisfies(condition)`.",
                   "`execute(digits)` runs the route and returns a HyperResult (NoCertifiedMethod when the status is "
                   "'no_certified_method'); `replay()` runs it again at the recorded digits; `to_dict()` is a "
                   "JSON-able record; plans are deterministic functions of the input and the options."],
          setup=_HSETUP,
          examples={"Basic examples": ["p = hyper_plan(hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), 3 + I))\n"
                                       "p.method, p.status, p.trust",
                                       "[(c.method, c.status) for c in p.candidates][:4]",
                                       "p.execute(20).value"]},
          related=["hypergeom.hyper_plan", "hyper_eval", "hypergeom.HyperResult"], guides=G),
    entry("hypergeom.hyper_eval_batch",
          [("hypergeom.hyper_eval_batch(exprs, digits=30, **options)",
            "hyper_eval of every expression with the plan cache on: nearby inputs with the same signature reuse the "
            "method of the first plan.")],
          module="wolfsymb.hypergeom",
          summary="Certified evaluation of many hypergeometric expressions with cached plans (H-B17).",
          details=["The plan signature is the region of the argument, the integer-difference flags of the parameters "
                   "and the options; a cached method is still executed and certified for each input (only the "
                   "planning is skipped). Other options are passed to hyper_eval.",
                   "For many double-precision values use the fast path instead (hypergeom.fast.hyper_fast, "
                   "evaluate_batch)."],
          setup=_HSETUP,
          examples={"Basic examples": ["rs = hyper_eval_batch([hypergeometric2F1(R(1, 3) + R(k, 100), R(1, 2), R(3, 4), 3) "
                                       "for k in range(5)], digits=20)\n[r.plan.cached for r in rs], rs[0].value"]},
          related=["hyper_eval", "hypergeom.hyper_plan", "hypergeom.fast.fast_evaluate_batch", "evaluate_batch"],
          guides=G, trust="numerically_enclosed (each value certified)"),
    entry("hypergeom.plan_appell",
          [("hypergeom.plan_appell(e, digits=30, method='auto', goal='certified', allow=None, certified=True, "
            "path=None, convention='principal')",
            "the plan of an Appell head with numerical arguments: special_case, appell_series, pfaffian_transport or "
            "mpmath (what hyper_plan does for appellF1..F4)."),
           ("hypergeom.describe_appell(e)", "(kind, parameters, x, y) of an Appell call, or None."),
           ("hypergeom.appell_series(e)", "(HornSeries with the head's parameters, the point (x, y) as exact "
                                          "Gaussian rationals or None).")],
          module="wolfsymb.hypergeom", aliases=["describe_appell", "appell_series", "APPELL_HEADS"],
          summary="The planner of the Appell heads and its helpers (the bridge from appellF1..F4 to the Horn layer).",
          details=["Candidates: `special_case` (an exact reduction to 2F1, hypergeom.appell.RULES), `appell_series` "
                   "(the double series in C++ with a certified tail bound, near the origin), `pfaffian_transport` "
                   "(the series at a scaled point, then certified Pfaffian transport along the radial path or the "
                   "given path), `mpmath` (heuristic, certified=False only).",
                   "`convention`: 'principal' (default: the radial continuation, limit from below on the cuts) or "
                   "'mathematica' (Mathematica's AppellF3 sheet where its rule is known: the principal value for "
                   "|x| < 1, the four-term F3 -> F2 formula for real x > 1, y > 0; NoCertifiedMethod elsewhere).",
                   "`APPELL_HEADS` maps each head name to (kind, number of parameters, Horn constructor name)."],
          options={"digits": "target digits", "method": "force one candidate", "goal": "as in hyper_plan",
                   "allow": "restrict the candidates", "certified": "False admits the heuristic mpmath route",
                   "path": "an exact polygon (points (x, y)) from near the origin: the value on that sheet",
                   "convention": _CONVENTION},
          setup=_HSETUP,
          examples={"Basic examples": ["A = appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2))\n"
                                       "describe_appell(A)",
                                       "p = plan_appell(A, digits=15)\np.method, [(c.method, c.status) for c in p.candidates]",
                                       "H, point = appell_series(A)\npoint, H.rank"],
                    "Options": ["plan_appell(A, digits=15, method='auto', goal='certified', allow=None, certified=True, "
                                "path=None, convention='principal').method"]},
          related=["appellF1", "hypergeom.hyper_plan", "hypergeom.multi_eval"], guides=G),
]
for _e in ENTRIES:
    if _e.name == "hypergeom.pfq_derivative_node":
        _e.aliases = sorted(set(_e.aliases) | {"derivative_target"})
        _e.usage = list(_e.usage) + [("hypergeom.derivative_target(e)",
                                      "(a list, b list, z, mu orders, nu orders, z order) of a parameter-derivative "
                                      "node, or None.")]
        _e.examples.setdefault("Scope", []).append(
            "from wolfsymb.hypergeom import derivative_target\n"
            "derivative_target(diff(hypergeometric2F1(a, R(1, 2), R(3, 4), z), a))")
del _e

GUIDE["sections"] = list(GUIDE["sections"]) + [
    ("Results, plans and batches", ["hypergeom.HyperResult", "hypergeom.Plan", "hypergeom.hyper_eval_batch",
                                    "hypergeom.plan_appell"])]

# ---- the fields of the result objects (constructor parameters; normally filled by hyper_eval / hyper_plan)
for _e in ENTRIES:
    if _e.name == "hypergeom.HyperResult":
        _e.options = {
            "sheet": "'principal' or the sheet (homotopy class) of the given path",
            "path": "the continuation path when one was given (None otherwise)",
            "warnings": "message codes raised on the way (W_HEURISTIC, W_NEAR_SINGULAR, W_PRECISION)",
            "exact": "the exact value when the expression folded to a number (None otherwise)",
            "enclosure": "the exact complex ball (CBall) behind `value`",
            "relation": "the exact identity used by the route, when it has one (goal='symbolic_relation')",
            "method": "the route that produced the value (arb_direct, transport, parameter_shifts, ...)",
            "crosscheck": "results of the independent checks requested with crosscheck=True"}
        _e.examples["Options"] = [
            "# the fields are filled by hyper_eval; dataclasses.replace makes a modified copy\n"
            "import dataclasses\n"
            "r2 = dataclasses.replace(r, sheet=r.sheet, path=r.path, warnings=list(r.warnings), exact=r.exact,\n"
            "                         enclosure=r.enclosure, relation=r.relation, method=r.method,\n"
            "                         crosscheck=dict(r.crosscheck))\nr2.value == r.value, r2.enclosure is r.enclosure"]
    if _e.name == "hypergeom.Plan":
        _e.options = {
            "warnings": "message codes attached while planning",
            "cached": "True when the method came from the plan cache (cache=True)",
            "signature": "the cache key: kind, region of the argument, integer-difference flags and options",
            "prefactor": "accepted for compatibility and ignored"}
        _e.examples["Options"] = [
            "# plans are built by hyper_plan; the constructor takes the same fields\n"
            "q = Plan(p.target, p.spec, p.digits, p.goal, p.requested_method, p.allow, p.certified, p.path,\n"
            "         p.anchor_request, p.candidates, p.chosen, warnings=p.warnings, cached=p.cached,\n"
            "         signature=p.signature, prefactor=None)\nq.method, q.signature[:5]"]
del _e

GUIDE["summary"] = GUIDE["summary"].rstrip() + (
    " `evaluate(..., backend='arb')` is Arb's direct method; `hyper_eval` plans a certified route also where it "
    "stops (q+1Fq at |z| >= 1 and at z = 1, far parameter shifts, resonant limits, divergent series under a stated "
    "summation) and says how (`plan.explain()`). Appell heads take `convention='principal'` (the radial "
    "continuation, cuts from below; default) or `'mathematica'` (Mathematica's AppellF3 sheet where its rule is "
    "known). User guide: docs_external/hypergeometric.md.\n")

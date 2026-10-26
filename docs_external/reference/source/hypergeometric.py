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
        ("The engine", ["hyper", "hyper_eval", "hyper_simplify"]),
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
          "Values: p ≤ q entire (acb_hypgeom_pfq); p = q + 1 for |z| < 1 (and 1F0 = (1 − z)^(−a) everywhere); "
          "continuation of q+1Fq beyond the unit disc and the value at z = 1 are HG3/HG4 work and raise "
          "`NoCertifiedMethod`, as do non-terminating p > q + 1 series (no value without a stated summation).",
          COMMON, POLE,
          "d/dz in closed form; a derivative in a parameter raises (HG4: parameter jets). Series in z at 0."],
         ["hypergeometricPFQ([1, 2, 3], [4, 5], x)", "hypergeometricPFQ([a, b], [c], x)",
          "evaluate(hypergeometricPFQ([1, 2, 3], [Fraction(5, 2), Fraction(7, 2)], Fraction(1, 3)), backend='arb', digits=25)",
          "diff(hypergeometricPFQ([1, a, 2], [b, 3], x), x)"],
         scope=["to_mathematica(hypergeometricPFQ([1, 2, 3], [4, 5], x))", "series(hypergeometricPFQ([1, 2, 3], [4, 5], x), x, 0, 2)",
                "evaluate(hypergeometricPFQ([-2, 1, 1], [], 5), backend='arb')"],
         issues=["# raises: 3F2 beyond the unit disc needs analytic continuation (HG3/HG4)\n"
                 "evaluate(hypergeometricPFQ([1, 2, 3], [4, 5], 2), backend='arb')"],
         ws="hypergeometricPFQ({1, 2, 3}, {4, 5}, x)\nN(hypergeometricPFQ({1, 2, 3}, {5/2, 7/2}, 1/3), 15)",
         mma="HypergeometricPFQ[{a..}, {b..}, z]", tex="ₚF_q(a; b; z)", aliases=["HypergeometricPFQ"],
         errors={"E_PARAMETER_POLE": "a lower parameter at a pole of the ordinary function",
                 "E_NO_CERTIFIED_METHOD": "q+1Fq with |z| >= 1, or a divergent p > q + 1 series"}),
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
                          "a HyperResult: the value (a certified ball, or the exact number), its trust label, the plan.")],
          module="wolfsymb", impl="wolfsymb.hypergeom.hyper_eval",
          summary="Certified evaluation of hypergeometric expressions with a trust label and an explainable plan.",
          returns="HyperResult(value, trust, plan, digits, sheet='principal', warnings); plan.explain() is readable; "
                  "equals_exact(v) tests an exact value.",
          details=["Trust: `symbolically_certified` when the expression folds to an exact number (e.g. a regularized "
                   "function at z = 0), `numerically_enclosed` for an Arb ball (`heuristic` only for an estimated tail).",
                   "The plan names the method per head: the Arb routine and its integer-difference flags, an exact "
                   "polynomial sum for a terminating series, Gauss's sum at z = 1, the shifted series of a regularized "
                   "function at a pole, or why there is no certified method (HG3/HG4 continuation).",
                   "Initial version (HG-01): the principal sheet only; continuation paths and the stable shift planner "
                   "come with HG3/HG2."],
          options={"z": {"type": "number | None", "default": None, "doc": "the value of the heads' argument"},
                   "digits": {"type": "int", "default": 30, "doc": "significant digits of the ball"},
                   "substitutions": {"type": "Mapping | None", "default": None, "doc": "values of symbols, substituted first"}},
          errors={"E_PARAMETER_POLE": "a pole of the ordinary function", "E_NO_CERTIFIED_METHOD": "no certified method yet"},
          setup=SETUP,
          examples={"Basic examples": ["res = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(1, 5), x), z=3)\nres.value, res.trust",
                                       "print(hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(4, 3), Fraction(1, 5), Fraction(1, 2))).plan.explain())"],
                    "Options": ["hyper_eval(hyper([1, 1], [0], x, regularized=True), z=0, digits=80).equals_exact(0)",
                                "hyper_eval(hyper([a, 1], [2], x), substitutions={a: 1, x: Fraction(1, 2)}, digits=20).value"],
                    "Possible issues": ["# raises: the ordinary function at a pole raises; the regularized one is finite\n"
                                        "hyper_eval(hypergeometric2F1(1, 1, 0, x), z=Fraction(1, 2))"],
                    "Scripts": ["%ws\nhyperEval(hyper({1/2, 1/2}, {1}, 1/3), 20)"]},
          aliases=["hyperEval"], related=["hyper", "evaluate", "hyper_simplify"], guides=G, algorithms=ARB,
          trust="numerically_enclosed: Arb balls; symbolically_certified: exact L0 values"),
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

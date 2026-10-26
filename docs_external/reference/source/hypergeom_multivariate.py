"""Reference sources: multivariate hypergeometric functions (HG5, research release; docs/plan-hypergeometric.md,
HGE-1 §9, §12.6): Horn series from coefficient ratios, Appell F1-F4 and Lauricella F_D, annihilators, Groebner
bases, Pfaffian systems with the integrability check, singular loci, convergence regions, resonance diagnostics,
certified series data and Pfaffian path transport, germs with winding classes, monodromy."""

from build_reference import entry

G = ["hypergeometric-multivariate"]
SETUP = ("from wolfsymb.hypergeom import *\n"
         "from fractions import Fraction as Fr\n"
         "import mpmath\n"
         "R = rational\n")
M = "wolfsymb.hypergeom"
MS = "wolfsymb.hypergeom.sheets"

GUIDE = dict(
    name="hypergeometric-multivariate",
    title="Multivariate hypergeometric functions (Appell, Lauricella, Horn)",
    summary="""
A Horn series sum c_n z^n is given by its rational coefficient ratios c_{n+e_i}/c_n. From them WolfSymb builds
the Horn operators in θ-form, a Gröbner basis of the left ideal in the rational θ-algebra, the Pfaffian system
dY/dz_i = A_i Y for Y = (θ^s F) over the standard monomials (holonomic rank: F1 3, F2/F3/F4 4, F_D^(d) d+1), checks
integrability d_i A_j − d_j A_i − [A_i, A_j] = 0 exactly, and reads off the singular locus, the residues (local
exponents along each component and at infinity) and the parameter loci where the generic statements fail.
Values are certified: the multiple series near the origin with a rigorous tail bound, then Taylor steps of the
Pfaffian system along a polygon that avoids the singular locus (majorant bounds, as for univariate holonomic
continuation). The principal value is the continuation along the radial path (the Mittag-Leffler star); a germ
records its path and the winding numbers around every component, so loops give monodromy and non-homotopic
paths give different sheets. For the Appell F1 arrangement x y (x − 1)(y − 1)(x − y) = 0 paths also get their exact
homotopy class (a pure braid on the points 0, 1, x, y; Artin's faithful action on F_4 decides equality, and the
class is printed as a word in π1 = F_3 ⋊ F_2), and sheet equality is decided: "same" (homotopic, or differing by a
loop near the origin where F1 is analytic), "different" (certified disjoint germ vectors or transport matrices) or
"undecided". Research release (HGE-1 §16): two and three variables, rank ≤ 5. The heads
appellF1..appellF4 (Mathematica AppellF1..AppellF4) use this layer for their values outside the double series'
region (evaluate, hyper_eval), with the cuts approached from below as in Mathematica.
Gates: F1(x, 0) and F1(x, x) equal 2F1 to 60 digits inside and outside the unit polydisk; special-parameter
reductions of F1, F2, F3, F4 to 2F1 at generic points outside the series regions agree with Arb to 58 digits;
the published F2 values of HyperPrecision (2026) and the four F3 sheets of Bezuglov et al. (2026) are reproduced.
""",
    sections=[
        ("Series and families", ["hypergeom.horn_series", "hypergeom.appell_f1", "hypergeom.appell_f2",
                                 "hypergeom.appell_f3", "hypergeom.appell_f4", "hypergeom.lauricella_fd"]),
        ("Holonomic data", ["hypergeom.horn_pfaffian_system", "hypergeom.HornSeries", "hypergeom.PfaffianSystem"]),
        ("Values and continuation", ["hypergeom.multi_eval", "hypergeom.multi_germ", "hypergeom.multi_continue",
                                     "hypergeom.MultiGerm"]),
        ("Monodromy and paths", ["hypergeom.multi_monodromy", "hypergeom.multi_transport", "hypergeom.multi_loop",
                                 "hypergeom.multi_path"]),
        ("Sheets and homotopy classes (F1)", ["hypergeom.sheets.loop_class", "hypergeom.sheets.PathClass",
                                              "hypergeom.sheets.compare_germs", "hypergeom.sheets.same_continuation"]),
    ],
    tutorial="""
```python
from wolfsymb import *
from wolfsymb.hypergeom import *
F1 = appell_f1()                                   # symbolic parameters a, b1, b2, c
F1.rank, F1.standard_monomials()                   # 3, [(0, 0), (0, 1), (1, 0)]
S = F1.pfaffian(); S.integrability()               # True
S.singular_locus()                                 # [x, y, x - 1, x - y, y - 1]
F1.resonant_locus()["conditions"]                  # exponent differences that must avoid the integers
H = appell_f1(rational(1, 3), rational(1, 2), rational(2, 7), rational(5, 4))
multi_eval(H, (-2, rational(-3, 2)), digits=60).value       # outside |x|, |y| < 1: radial continuation
multi_eval(H, (rational(7, 2), 0), digits=30)                # x > 1 on y = 0 is a cut: BranchRequired
m = multi_monodromy(H, multi_loop((rational(1, 2), rational(1, 4)), 0, 1))   # a loop around x = 1
m.winding, m.before, m.after
```
""",
)

ALG = """
- Operators: L_i = Q_i(θ − e_i) − z_i P_i(θ) from c_{n+e_i}/c_n = P_i(n)/Q_i(n) (θ_i = z_i ∂_i, coefficients on
  the left). Gröbner basis: Buchberger in the rational θ-algebra Q(params)(z)⟨θ⟩ (graded reverse lexicographic
  order; Leibniz' rule θ^β c = Σ_γ C(β, γ) θ^γ(c) θ^{β−γ}); exact rational-function arithmetic. Pfaffian matrices
  by normal forms of θ_i θ^s; A_i = B_i/z_i. Horn's theorem for the convergence domain (J. Horn, Math. Ann. 34
  (1889); H. M. Srivastava, P. W. Karlsson, *Multiple Gaussian Hypergeometric Series*, 1985, §1.3–1.5).
- Series data: c_n = Π (α_j)_{l_j·n} / Π (β_k)_{m_k·n} with l, m ∈ {0,1}^d; |(α)_s| ≤ s!(s+1)^{A−1},
  |(β)_s| ≥ s!/(C_β (s+1)^{δ}) (δ = 1 − Re β), factorial balance by multinomial bounds, so the tail beyond total
  degree N is at most C (N+1)^p g^N/(1 − q) (g = max G_i |z_i| < 1); summed in Arb ball arithmetic.
- Transport: on a segment z(t) the system becomes D(z(t)) Y' = N(t) Y; Taylor steps inside certified root-free
  disks of D (Braess–Hadeler inclusion), coefficients by recurrence in floating point, the error through the
  residual q = D Y_N' − N Y_N and the Cauchy majorant bound ‖e(h)‖ ≤ (1 − h/ρ')^{−(Mρ'+1)} B Σ ‖q_m‖ h^{m+1}/(m+1);
  precision escalation (NumGfun design: M. Mezzarobba, arXiv:1002.3077, arXiv:1607.01967).
- Literature for the multivariate strategy: S. Banik, S. Bera, *HyperPrecision* (arXiv:2605.30216, 2026);
  M. A. Bezuglov, B. A. Kniehl, A. I. Onishchenko, O. L. Veretin, *Numerical analytical continuation of
  multivariate hypergeometric functions*, Nucl. Phys. B 1030 (2026) 117627; B. Ananthanarayan, S. Bera, S. Friot,
  T. Pathak, *Olsson.wl & ROC2.wl*, CPC 300 (2024) 109162; S. Bera, T. Pathak, CPC (2024) 109386
  (arXiv:2403.02237). DLMF 16.13–16.16. No code from these packages is used.
"""

ERR = {"E_UNSUPPORTED_DOMAIN": "a path through the singular locus, symbolic parameters, a malformed point",
       "E_BRANCH_REQUIRED": "the radial path to the target meets the singular locus (a cut): give a path",
       "E_NO_CERTIFIED_METHOD": "a point on a singular component not through the origin, or ratios outside the "
                                "Pochhammer form of the certified tail bound",
       "E_PARAMETER_POLE": "a lower parameter at a non-positive integer",
       "E_RESONANCE": "a parameter point where the generic Pfaffian matrices are infinite and the rank changes"}

ENTRIES = [
    entry("hypergeom.horn_series",
          [("hypergeom.horn_series(indices, variables, coefficient_ratio, base_coefficient=1)",
            "the Horn series Σ c_n z^n with c_0 = base_coefficient and c_{n+e_i}/c_n = coefficient_ratio[n_i].")],
          module=M,
          summary="A multivariate Horn series from its coefficient ratios (HGE §9.1).",
          details=["The denominator of the i-th ratio must contain (n_i + 1) (so c_n has 1/n_i!); otherwise the Horn "
                   "operator would not annihilate the series and the call raises.",
                   "Free symbols other than the indices are parameters; ``values`` (or ``with_values``) give them "
                   "numbers for the numerics.",
                   "Methods: ``annihilators``, ``groebner``, ``standard_monomials``, ``rank``, ``pfaffian``, "
                   "``in_convergence_region``, ``local_exponents``, ``resonant_locus``, ``rank_at``, ``series``, "
                   "``coefficient``, ``pochhammer``."],
          setup=SETUP,
          examples={"Basic examples": [
              "m, n, x, y, a, b1, b2, c = symbols('m n x y a b1 b2 c')\n"
              "H = horn_series([m, n], [x, y], {m: (a + m + n)*(b1 + m)/((c + m + n)*(m + 1)),\n"
              "                                 n: (a + m + n)*(b2 + n)/((c + m + n)*(n + 1))})\n"
              "H.rank",
              "H.annihilators()[0]",
              "H.series(2)"],
              "Scope": ["H.pfaffian().singular_locus()", "H.pochhammer()"],
              "Possible issues": ["# raises: the ratio needs a factor (n + 1)\n"
                                  "horn_series([m, n], [x, y], {m: (a + m)/(c + m), n: (a + n)/((c + n)*(n + 1))})"]},
          errors={"E_UNSUPPORTED_DOMAIN": "a ratio without the factor (n_i + 1), or the wrong number of ratios"},
          trust="exact (rational-function arithmetic)", algorithms=ALG, status="experimental",
          related=["hypergeom.appell_f1", "hypergeom.horn_pfaffian_system", "hypergeom.multi_eval"], guides=G),
    entry("hypergeom.appell_f1",
          [("hypergeom.appell_f1(a, b1, b2, c)",
            "Appell F1(a; b1, b2; c; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n as a Horn series "
            "(parameters left out stay symbolic).")],
          module=M,
          summary="Appell's F1 (DLMF 16.13.1): rank 3, singular locus xy(x−1)(y−1)(x−y) = 0.",
          details=["Convergence max(|x|, |y|) < 1; the principal sheet is (C ∖ [1, ∞))² (the Euler-integral domain).",
                   "Reductions used as oracles: F1(x, 0) = 2F1(a, b1; c; x), F1(x, x) = 2F1(a, b1 + b2; c; x), "
                   "F1(a; b1, b2; b1 + b2; x, y) = (1 − y)^(−a) 2F1(a, b1; b1 + b2; (x − y)/(1 − y)) (DLMF 16.16)."],
          setup=SETUP,
          examples={"Basic examples": ["F = appell_f1()\nF.rank, F.standard_monomials()",
                                       "F.pfaffian().singular_locus()",
                                       "H = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\n"
                                       "multi_eval(H, (R(1, 10), R(1, 20)), digits=30).value"],
                    "Scope": ["# outside the polydisk and on the diagonal (a component through the origin)\n"
                              "multi_eval(H, (-2, R(-3, 2)), digits=30).value",
                              "r = multi_eval(H, (-4, -4), digits=30)\n"
                              "r.ball.agrees(mpmath.hyp2f1(mpmath.mpf(1)/3, mpmath.mpf(1)/2 + mpmath.mpf(2)/7, "
                              "1.25, -4), 25)"],
                    "Properties and relations": ["F.local_exponents()", "F.resonant_locus()['conditions']"]},
          trust="numerically_enclosed values; exact symbolic data", algorithms=ALG, status="experimental",
          related=["appellF1", "hypergeom.appell_f2", "hypergeom.multi_eval", "hypergeometric2F1"], guides=G),
    entry("hypergeom.appell_f2",
          [("hypergeom.appell_f2(a, b1, b2, c1, c2)",
            "Appell F2(a; b1, b2; c1, c2; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c1)_m(c2)_n m! n!) x^m y^n.")],
          module=M,
          summary="Appell's F2 (DLMF 16.13.2): rank 4, convergence |x| + |y| < 1.",
          details=["Singular locus xy(x−1)(y−1)(x+y−1) = 0; principal sheet: 1 outside the parallelogram spanned by "
                   "0, x, y (for real points max(0, x) + max(0, y) < 1).",
                   "Reduction: F2(a; b1, b2; b1, c2; x, y) = (1 − x)^(−a) 2F1(a, b2; c2; y/(1 − x))."],
          setup=SETUP,
          examples={"Basic examples": ["H = appell_f2(R(6, 5), R(7, 6), R(3, 2), R(-1, 2), R(-2, 7))\n"
                                       "multi_eval(H, (R(-13, 11), R(4, 9)), digits=20).value"],
                    "Applications": ["# HyperPrecision (arXiv:2605.30216) Table 2 prints 9.15734059903726 and, at "
                                     "(-9/4, -11/6), 0.792005709611611",
                                     "multi_eval(H, (R(-9, 4), R(-11, 6)), digits=20).value"]},
          trust="numerically_enclosed", algorithms=ALG, status="experimental",
          related=["hypergeom.appell_f1", "hypergeom.appell_f4"], guides=G),
    entry("hypergeom.appell_f3",
          [("hypergeom.appell_f3(a1, a2, b1, b2, c)",
            "Appell F3(a1, a2; b1, b2; c; x, y) = Σ (a1)_m(a2)_n(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n.")],
          module=M,
          summary="Appell's F3 (DLMF 16.13.3): rank 4, singular locus xy(x−1)(y−1)(xy−x−y) = 0.",
          details=["The radial (principal) continuation can differ from Mathematica's AppellF3 off the real axis: at "
                   "(2 − i, 3 + i) the radial path gives Maple's value −1.8122092 + 0.3425970 i, Mathematica's "
                   "−3.7786647 + 3.9434886 i is the path with one extra counterclockwise loop around y = 1 "
                   "(Bezuglov et al. 2026, eq. 6.38)."],
          setup=SETUP,
          examples={"Basic examples": ["H = appell_f3(1, R(1, 2), R(1, 3), R(1, 4), R(1, 5))\n"
                                       "r = multi_eval(H, ((2, -1), (3, 1)), digits=15)\nr.value",
                                       "r.germ.winding"]},
          trust="numerically_enclosed", algorithms=ALG, status="experimental",
          related=["hypergeom.appell_f1", "hypergeom.multi_continue"], guides=G),
    entry("hypergeom.appell_f4",
          [("hypergeom.appell_f4(a, b, c1, c2)",
            "Appell F4(a, b; c1, c2; x, y) = Σ (a)_{m+n}(b)_{m+n}/((c1)_m(c2)_n m! n!) x^m y^n.")],
          module=M,
          summary="Appell's F4 (DLMF 16.13.4): rank 4, convergence √|x| + √|y| < 1.",
          details=["Singular locus xy((1 − x − y)² − 4xy) = 0; the radial path meets the conic for real x, y > 0 "
                   "with √x + √y > 1 (BranchRequired there).",
                   "Reduction (Bailey): F4(a, b; c, a+b−c+1; X(1−Y), Y(1−X)) = 2F1(a, b; c; X) 2F1(a, b; a+b−c+1; Y)."],
          setup=SETUP,
          examples={"Basic examples": ["F = appell_f4()\nF.pfaffian().singular_locus()",
                                       "F.in_convergence_region((0.2, 0.2)), F.in_convergence_region((0.3, 0.25))",
                                       "a, b, c = R(1, 3), R(2, 5), R(3, 4)\nH = appell_f4(a, b, c, a + b - c + 1)\n"
                                       "multi_eval(H, (R(-2, 3), R(-1, 2)), digits=30).value",
                                       "evaluate(hypergeometric2F1(a, b, c, R(-1, 2)) * "
                                       "hypergeometric2F1(a, b, a + b - c + 1, R(-1, 3)), backend='arb', digits=30)"]},
          trust="numerically_enclosed", algorithms=ALG, status="experimental",
          related=["hypergeom.appell_f2"], guides=G),
    entry("hypergeom.lauricella_fd",
          [("hypergeom.lauricella_fd(a, b, c)",
            "Lauricella F_D^(d)(a; b_1..b_d; c; z_1..z_d) = Σ (a)_{|n|} Π(b_i)_{n_i}/((c)_{|n|} Π n_i!) z^n "
            "(b a list of d parameters).")],
          module=M,
          summary="Lauricella's F_D in d variables: rank d + 1, convergence max |z_i| < 1.",
          setup=SETUP,
          examples={"Basic examples": ["F = lauricella_fd(d=3)\nF.rank, F.pfaffian().singular_locus()",
                                       "# b3 = 0 reduces F_D to F1 in the first two variables\n"
                                       "H = lauricella_fd(R(1, 3), [R(1, 2), R(2, 7), 0], R(5, 4))\n"
                                       "multi_eval(H, (-2, R(-3, 2), R(1, 5)), digits=20).value"]},
          trust="numerically_enclosed", algorithms=ALG, status="experimental",
          related=["hypergeom.appell_f1"], guides=G),
    entry("hypergeom.horn_pfaffian_system",
          [("hypergeom.horn_pfaffian_system(H)",
            "the Pfaffian system dY/dz_i = A_i Y of the Horn series H for Y = (θ^s F) over the standard monomials.")],
          module=M,
          summary="The Pfaffian (integrable connection) system of a Horn series (HGE §9.1).",
          details=["Convention dY/dz_i = A_i Y: integrability is d_i A_j − d_j A_i − [A_i, A_j] = 0 with "
                   "[A, B] = AB − BA (``integrability()``; ``integrability(sign=+1)`` tests the other sign).",
                   "``B`` holds the θ-form (θ_i Y = B_i Y); ``gauge(G)`` changes the basis (A ↦ G A G⁻¹ + (∂G) G⁻¹); "
                   "``residue(f)`` the residue matrix along a component, ``residue_at_infinity()`` (two variables).",
                   "For F1 in the θ-basis A_x and A_y commute, so both sign conventions hold; for F2, F3, F4 only the "
                   "correct one does."],
          setup=SETUP,
          examples={"Basic examples": ["S = horn_pfaffian_system(appell_f2())\nS.rank, S.basis",
                                       "S.integrability(), S.integrability(sign=+1)",
                                       "S.singular_locus()"],
                    "Properties and relations": ["S.residue(symbol('x') + symbol('y') - 1)"]},
          trust="exact", algorithms=ALG, status="experimental",
          related=["hypergeom.horn_series", "hypergeom.multi_transport"], guides=G),
    entry("hypergeom.HornSeries",
          [("hypergeom.HornSeries(indices, variables, ratios, base=1, parameters=None, name='', values=None)",
            "the Horn series object (see horn_series); holds the operators, Gröbner basis and Pfaffian system.")],
          module=M, summary="Horn series objects.",
          details=["``rank_at(values)`` recomputes the Gröbner basis at a parameter point: None when the specialised "
                   "Horn ideal is not holonomic (for F1 on c = a + 1, where the generic basis divided by a − c + 1). "
                   "``resonant_locus()`` lists the parameter divisors and the exponent differences that must avoid "
                   "the integers (exponents from residues are defined modulo integers in the θ-basis)."],
          setup=SETUP,
          examples={"Basic examples": ["F = appell_f1()\nrl = F.resonant_locus()\nrl['groebner_divisor'], "
                                       "rl['conditions']",
                                       "a, b1, b2, c = symbols('a b1 b2 c')\n"
                                       "F.rank_at({a: 1, b1: R(1, 2), b2: R(1, 3), c: R(7, 4)}), "
                                       "F.rank_at({a: 1, b1: R(1, 2), b2: R(1, 3), c: 2})"]},
          trust="exact", algorithms=ALG, status="experimental", related=["hypergeom.horn_series"], guides=G),
    entry("hypergeom.PfaffianSystem",
          [("hypergeom.PfaffianSystem.from_matrices(A, variables)",
            "a Pfaffian system from explicit matrices A_i (dY/dz_i = A_i Y), for systems not built from ratios.")],
          module=M, summary="Pfaffian systems (explicit or from Horn series).",
          setup=SETUP,
          examples={"Basic examples": ["x, y = symbols('x y')\n"
                                       "S = PfaffianSystem.from_matrices([[[R(1, 3)/(x - 1)]], [[R(1, 2)/(y - 1)]]], "
                                       "(x, y))\nS.integrability(), S.singular_locus()"]},
          trust="exact", algorithms=ALG, status="experimental", related=["hypergeom.horn_pfaffian_system"], guides=G),
    entry("hypergeom.multi_eval",
          [("hypergeom.multi_eval(H, point, digits=30)",
            "the certified value of the Horn function H at the exact point (principal sheet: radial continuation), "
            "as a HyperResult."),
           ("hypergeom.multi_eval(H, point, path=P)", "the value continued along the exact polygon P from the "
                                                      "principal germ at P[0].")],
          module=M,
          summary="Certified values of multivariate hypergeometric functions (HGE §9.2).",
          details=["Initial data from the multiple series at s·point (s = 2^−k chosen for the tail bound), then "
                   "Pfaffian transport along the radial segment. ``result.germ`` is the MultiGerm, ``result.ball`` the "
                   "exact ball, ``result.plan.explain()`` the steps.",
                   "Points on a component through the origin (F1: x = 0, y = 0, x = y) are evaluated by the restricted "
                   "system on that line, with the residue condition R·Y = 0 checked (it certifies that the germ "
                   "being continued is the analytic one).",
                   "Points are exact: Python ints, Fractions, (re, im) pairs, complex numbers with exact binary parts, "
                   "or numeric Exprs."],
          setup=SETUP + "H = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\n",
          examples={"Basic examples": ["r = multi_eval(H, (R(1, 2), R(-1, 3)), digits=40)\nr.value",
                                       "print(r.plan.explain())"],
                    "Scope": ["multi_eval(H, ((R(3, 4)), (0, 1)), digits=30).value",
                              "# on the axis y = 0 and outside |x| < 1: equals 2F1(a, b1; c; x)\n"
                              "multi_eval(H, (-3, 0), digits=30).value",
                              "evaluate(hypergeometric2F1(R(1, 3), R(1, 2), R(5, 4), -3), backend='arb', digits=30)"],
                    "Options": ["# path=: a non-principal sheet (passing below x = 1 to x = 3/2)\n"
                                "multi_eval(H, None, path=[(R(1, 2), R(1, 4)), ((1, R(-1, 2)), R(1, 4)), "
                                "(R(3, 2), R(1, 4))], digits=20).value"],
                    "Possible issues": ["# raises BranchRequired: the radial path meets x = 1\n"
                                        "multi_eval(H, (2, R(1, 4)))",
                                        "# raises NoCertifiedMethod: the point is on x = 1\n"
                                        "multi_eval(H, (1, R(1, 4)))"]},
          errors=ERR, trust="numerically_enclosed (certified series tail + Pfaffian Taylor transport)",
          algorithms=ALG, status="experimental",
          related=["hypergeom.multi_continue", "hypergeom.multi_monodromy", "hyper_eval"], guides=G),
    entry("hypergeom.multi_germ",
          [("hypergeom.multi_germ(H, point, digits=30)", "the principal germ (MultiGerm) of H at the point.")],
          module=M, summary="Principal germs of multivariate Horn functions.",
          setup=SETUP + "H = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\n",
          examples={"Basic examples": ["g = multi_germ(H, (R(1, 2), R(1, 4)), digits=20)\ng.Y", "g.winding"]},
          errors=ERR, trust="numerically_enclosed", algorithms=ALG, status="experimental",
          related=["hypergeom.multi_continue", "hypergeom.MultiGerm"], guides=G),
    entry("hypergeom.multi_continue",
          [("hypergeom.multi_continue(germ, path, digits=None)",
            "the germ continued along the exact polygon path (path[0] = germ.point); the value is recomputed along "
            "the whole path from the series point.")],
          module=M, summary="Analytic continuation of multivariate germs along paths avoiding the singular locus.",
          details=["Every segment is checked against the singular locus: a segment meeting it is refused "
                   "(UnsupportedDomainError), never stepped through.",
                   "Germs carry winding numbers around each component (the abelian class of the path); "
                   "``same_class`` compares them. Equal winding vectors are necessary, not sufficient, for homotopy.",
                   "For the F1 arrangement ``germ.path_class()`` is the exact homotopy class of the path relative to "
                   "the principal one (``.local``: certified principal sheet of F) and ``germ.same_sheet(other)`` "
                   "decides whether two germs agree (hypergeom.sheets)."],
          setup=SETUP + "H = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\nb = (R(1, 2), R(1, 4))\n",
          examples={"Basic examples": ["up = multi_continue(H, [b, ((1, R(1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], "
                                       "digits=20)\ndown = multi_continue(H, [b, ((1, R(-1, 2)), R(1, 4)), "
                                       "(R(3, 2), R(1, 4))], digits=20)\nup.value, down.value",
                                       "up.winding['x - 1'], down.winding['x - 1'], up.same_class(down)",
                                       "up.path_class(), down.path_class(), up.same_sheet(down).verdict"],
                    "Possible issues": ["# raises: the segment crosses x = 1\nmulti_continue(H, [b, (R(3, 2), R(1, 4))])"]},
          errors=ERR, trust="numerically_enclosed", algorithms=ALG, status="experimental",
          related=["hypergeom.multi_eval", "hypergeom.multi_monodromy"], guides=G),
    entry("hypergeom.MultiGerm",
          [("hypergeom.MultiGerm", "a certified germ: point, Y = (θ^s F) balls, value, path, winding numbers.")],
          module=M, summary="Germs of multivariate Horn functions.",
          setup=SETUP + "H = appell_f2(R(1, 3), R(2, 5), R(1, 7), R(3, 4), R(5, 3))\n",
          examples={"Basic examples": ["g = multi_germ(H, (R(-1, 2), R(1, 3)), digits=20)\ng.value, g.basis",
                                       "print('\\n'.join(g.trace))"]},
          trust="numerically_enclosed", status="experimental", related=["hypergeom.multi_germ"], guides=G),
    entry("hypergeom.multi_monodromy",
          [("hypergeom.multi_monodromy(H, loop, digits=30)",
            "the transport matrix M of the closed exact polygon loop (Y(end) = M Y(start)), its winding numbers, "
            "and F before and after the loop.")],
          module=M, summary="Monodromy of multivariate hypergeometric systems (H-B14).",
          details=["det M = exp(2πi Σ local exponents along the encircled component); for F1 around x = 1 the "
                   "eigenvalues are 1, 1, exp(2πi(c − a − b1)) and M − I has rank one."],
          setup=SETUP + "H = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\n",
          examples={"Basic examples": ["m = multi_monodromy(H, multi_loop((R(1, 2), R(1, 4)), 0, 1), digits=20)\n"
                                       "m.winding",
                                       "m.before, m.after",
                                       "import cmath\ncmath.exp(2j*cmath.pi*(5/4 - 1/3 - 1/2))"]},
          errors=ERR, trust="numerically_enclosed", algorithms=ALG, status="experimental",
          related=["hypergeom.multi_loop", "hypergeom.multi_transport"], guides=G),
    entry("hypergeom.multi_transport",
          [("hypergeom.multi_transport(H, path, digits=30)",
            "the certified transport matrix T(path) of the Pfaffian system of H (Y(end) = T Y(start)).")],
          module=M, summary="Transport matrices of Pfaffian systems along paths.",
          setup=SETUP + "H = appell_f4(R(1, 3), R(2, 5), R(3, 4), R(5, 3))\n",
          examples={"Basic examples": ["T = multi_transport(H, [(R(1, 16), R(1, 32)), ((R(-1, 2), R(1, 4)), (R(-1, 3), R(1, 5)))], "
                                       "digits=15)\nT[0, 0]"]},
          errors=ERR, trust="numerically_enclosed", algorithms=ALG, status="experimental",
          related=["hypergeom.multi_monodromy"], guides=G),
    entry("hypergeom.multi_loop",
          [("hypergeom.multi_loop(base, coordinate, around, radius=None, vertices=16)",
            "a lasso in one coordinate (the others fixed at base): to the circle around ``around``, once around "
            "(counterclockwise), and back.")],
          module=M, summary="Loops for multivariate monodromy.",
          setup=SETUP,
          examples={"Basic examples": ["multi_loop((R(1, 4), R(1, 4)), 0, R(3, 4), radius=R(1, 8), vertices=4)"]},
          status="experimental", related=["hypergeom.multi_monodromy", "hypergeom.multi_path"], guides=G),
    entry("hypergeom.multi_path",
          [("hypergeom.multi_path(*points)", "an exact polygon (list of points of exact Gaussian rationals).")],
          module=M, summary="Exact polygons in C^d.",
          setup=SETUP,
          examples={"Basic examples": ["multi_path((0, R(1, 2)), ((1, 1), R(1, 3)))"]},
          status="experimental", related=["hypergeom.multi_continue"], guides=G),
    entry("hypergeom.sheets.loop_class",
          [("loop_class(loop)", "the homotopy class (PathClass) of a closed exact polygon in the complement of the "
                                "Appell F1 arrangement, conjugated to the base point b* = (i/8, 1/16 + i/4).")],
          module=MS, impl=f"{MS}.loop_class", summary="Homotopy classes of loops for the Appell F1 arrangement.",
          details=["The complement of x y (x − 1)(y − 1)(x − y) = 0 is M_{0,5}; a path is a pure braid of the points "
                   "0, 1, x, y. The braid word comes from an exact generic projection (crossing times are rationals "
                   "on every segment); two loops are homotopic iff Artin's action on F_4 agrees (Artin's "
                   "representation is faithful): an exact decision.",
                   "The class prints as the combed word l = l_y . l_x of π1 = F_3 ⋊ F_2: l_x in x1, x0 (x around 1, "
                   "0), l_y in y1, y0, yx (y around 1, 0, x). The generators are the straight counter-clockwise "
                   "lassos from b*.",
                   "Loops at other base points are joined to b* by a canonical connector; a path through the locus "
                   "raises UnsupportedDomainError."],
          setup=SETUP + "from wolfsymb.hypergeom.sheets import *\nH = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\n" + "b = BASE_POINT\n",
          examples={"Basic examples": ["loop_class(multi_loop(b, 0, 1, radius=R(1, 4)))",
                                       "X1, Y1 = multi_loop(b, 0, 1, radius=R(1, 4)), multi_loop(b, 1, 1, radius=R(1, 4))\n"
                                       "loop_class(X1 + Y1[1:])"],
                    "Scope": ["# a commutator: abelian winding 0, but not null-homotopic\n"
                              "X1, Y1 = multi_loop(b, 0, 1, radius=R(1, 4)), multi_loop(b, 1, 1, radius=R(1, 4))\n"
                              "c = loop_class(X1 + Y1[1:] + X1[::-1][1:] + Y1[::-1][1:])\nc, c.trivial",
                              "# homotopic polygons have equal classes\n"
                              "loop_class(multi_loop(b, 0, 1, radius=R(1, 4))) == "
                              "loop_class(multi_loop(b, 0, 1, radius=R(1, 3), vertices=5))"],
                    "Possible issues": ["# raises: the segment passes through x = 1\n"
                                        "loop_class([(R(1, 2), R(1, 4)), (R(3, 2), R(1, 4)), (R(1, 2), R(1, 4))])"]},
          errors=ERR, trust="exact (braid-group decision; no numerics)", status="experimental",
          related=["hypergeom.sheets.same_continuation", "hypergeom.multi_monodromy"], guides=G),
    entry("hypergeom.sheets.PathClass",
          [("PathClass", "the class of a loop at b*: ``images`` (Artin automorphism, the exact invariant compared by "
                         "==), ``fiber``/``base`` words, ``text``, ``trivial``, ``local``, ``braid``.")],
          module=MS, impl=f"{MS}.PathClass", summary="Homotopy classes in the complement of the F1 arrangement.",
          details=["``trivial``: null-homotopic, so the continuation of the whole solution space is the identity.",
                   "``local``: the loop lies in the local fundamental group of the origin (loops of x and y near 0: "
                   "around x = 0, y = 0, x = y), decided as the stabilizer of the curve around the cluster {0, x, y}; "
                   "F1 is analytic there, so such a loop does not change F (it may change the other solutions)."],
          setup=SETUP + "from wolfsymb.hypergeom.sheets import *\nH = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\n",
          examples={"Basic examples": ["c = loop_class(multi_loop(BASE_POINT, 1, 0, radius=R(1, 32)))\n"
                                       "c.text, c.trivial, c.local"]},
          trust="exact", status="experimental", related=["hypergeom.sheets.loop_class"], guides=G),
    entry("hypergeom.sheets.compare_germs",
          [("compare_germs(g1, g2)", "decide whether two germs of F1 at the same point are the same germ "
                                     "(also ``g1.same_sheet(g2)``): a SheetDecision.")],
          module=MS, impl=f"{MS}.compare_germs", summary="Sheet equality of multivariate germs.",
          details=["\"same\": the paths differ by a loop in the local group of the origin (homotopic paths "
                   "included): certified without numerics. \"different\": the certified germ vectors Y = (θ^s F) "
                   "are disjoint balls in some entry. \"undecided\": non-homotopic paths whose germs agree to the "
                   "working precision (the monodromy may fix this germ, e.g. finite monodromy at rational "
                   "parameters).",
                   "Outside the F1 arrangement only the numerical comparison is available (never \"same\")."],
          setup=SETUP + "from wolfsymb.hypergeom.sheets import *\nH = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\n" + "b = (R(1, 2), R(1, 4))\n",
          examples={"Basic examples": ["up = multi_continue(H, [b, ((1, R(1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], digits=20)\n"
                                       "down = multi_continue(H, [b, ((1, R(-1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], digits=20)\n"
                                       "compare_germs(up, down)",
                                       "# a loop of y around x = y near the origin does not change F\n"
                                       "p = (R(1, 4), R(1, 8))\ng0 = multi_germ(H, p, digits=20)\n"
                                       "g1 = multi_continue(g0, multi_loop(p, 1, R(1, 4), radius=R(1, 16)), digits=20)\n"
                                       "compare_germs(g1, g0)"]},
          errors=ERR, trust="exact (same) / numerically_enclosed (different)", status="experimental",
          related=["hypergeom.multi_continue", "hypergeom.sheets.same_continuation"], guides=G),
    entry("hypergeom.sheets.same_continuation",
          [("same_continuation(H, path1, path2, digits=30, values=None)",
            "do two exact polygons with common endpoints continue the whole solution space of the Appell F1 "
            "system in the same way? A SheetDecision (verdict, reason, homotopic, loop, digits).")],
          module=MS, impl=f"{MS}.same_continuation", summary="Sheet equality by homotopy and certified monodromy.",
          details=["\"same\" iff the paths are homotopic (exact); \"different\" when the certified transport "
                   "matrices T(path1), T(path2) have disjoint balls in some entry; otherwise \"undecided\" "
                   "(non-homotopic, monodromy of the loop trivial to the working precision)."],
          setup=SETUP + "from wolfsymb.hypergeom.sheets import *\nH = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))\n" + "b = (R(1, 2), R(1, 4))\n",
          examples={"Basic examples": ["lp = multi_loop(b, 1, R(1, 2), radius=R(1, 8))   # y around x\n"
                                       "same_continuation(H, lp, [b], digits=20)",
                                       "same_continuation(H, multi_loop(b, 0, 1, radius=R(1, 4)), "
                                       "multi_loop(b, 0, 1, radius=R(1, 3), vertices=8), digits=20)"],
                    "Scope": ["# c - a - b1 = 1/2: twice around x = 1 is the identity matrix, but not homotopic\n"
                              "H2 = appell_f1(R(1, 8), R(1, 8), R(2, 7), R(3, 4))\n"
                              "one = multi_loop(b, 0, 1, radius=R(1, 4))\n"
                              "same_continuation(H2, one + one[1:], [b], digits=20)"],
                    "Options": ["F = appell_f1()\nvals = {'a': R(1, 3), 'b1': R(1, 2), 'b2': R(2, 7), 'c': R(5, 4)}\n"
                                "same_continuation(F, multi_loop(b, 0, 1, radius=R(1, 4)), [b], digits=15, "
                                "values=vals).verdict"]},
          errors=ERR, trust="exact (same) / numerically_enclosed (different)", status="experimental",
          related=["hypergeom.sheets.compare_germs", "hypergeom.multi_monodromy"], guides=G),
]


# ---- every documented option passed explicitly in an example (tests/unit/test_reference_examples_coverage.py)
_P1 = "vals = {'a': R(1, 3), 'b1': R(1, 2), 'b2': R(2, 7), 'c': R(5, 4)}\nF = appell_f1()\n"
OPTION_EXAMPLES = {
    "hypergeom.horn_series": [
        "m, n, x, y, a, c = symbols('m n x y a c')\n"
        "H = horn_series([m, n], [x, y], {m: (a + m + n)/((c + m + n)*(m + 1)), n: (a + m + n)/((c + m + n)*(n + 1))},\n"
        "                base_coefficient=2, parameters=[a, c], name='Phi')\nH, H.coefficient((0, 0)), H.rank"],
    "hypergeom.HornSeries": [
        "m, n, x, y, a, c = symbols('m n x y a c')\n"
        "H = HornSeries((m, n), (x, y), [(a + m + n)/((c + m + n)*(m + 1)), (a + m + n)/((c + m + n)*(n + 1))],\n"
        "               base=1, parameters=(a, c), name='Phi2', values={a: R(1, 3), c: R(5, 4)})\n"
        "multi_eval(H, (R(1, 10), R(1, 20)), digits=20).value"],
    "hypergeom.PfaffianSystem": [
        "S = appell_f1().pfaffian()\n"
        "T = PfaffianSystem(A=S.A, variables=S.variables, basis=S.basis, B=S.B, parameters=S.parameters)\n"
        "T.rank, T.integrability()"],
    "hypergeom.MultiGerm": [
        "# the fields trust, trace and restricted are filled by multi_germ / multi_continue; a copy keeps them\n"
        "g2 = MultiGerm(g.series, g.values, g.point, g.Y, g.path, g.winding, g.digits, g.basis,\n"
        "               trust=g.trust, trace=list(g.trace), restricted=g.restricted)\ng2.value, g2.trust"],
    "hypergeom.appell_f1": ["u, v = symbols('u v')\nappell_f1(x=u, y=v).pfaffian().singular_locus()"],
    "hypergeom.appell_f2": ["u, v = symbols('u v')\nappell_f2(x=u, y=v).pfaffian().singular_locus()"],
    "hypergeom.appell_f3": ["u, v = symbols('u v')\nappell_f3(x=u, y=v).pfaffian().singular_locus()"],
    "hypergeom.appell_f4": ["u, v = symbols('u v')\nappell_f4(x=u, y=v).pfaffian().singular_locus()"],
    "hypergeom.lauricella_fd": ["lauricella_fd(variables=symbols('p q'), d=2).rank"],
    "hypergeom.multi_eval": [_P1 + "multi_eval(F, (-2, R(-3, 2)), digits=20, values=vals).value"],
    "hypergeom.multi_germ": [_P1 + "multi_germ(F, (R(1, 2), R(1, 4)), digits=20, values=vals).value"],
    "hypergeom.multi_continue": [_P1 + "multi_continue(F, [(R(1, 2), R(1, 4)), ((1, R(1, 2)), R(1, 4)), "
                                 "(R(3, 2), R(1, 4))], digits=20, values=vals).value"],
    "hypergeom.multi_monodromy": [
        _P1 + "lp = multi_loop((R(1, 2), R(1, 4)), 0, 1)\n"
        "g0 = multi_germ(F, lp[0], digits=20, values=vals)\n"
        "multi_monodromy(F, lp, digits=20, values=vals, germ=g0).after"],
    "hypergeom.multi_transport": [_P1 + "multi_transport(F, [(R(1, 2), R(1, 4)), ((R(1, 2), R(1, 2)), R(1, 4))], "
                                  "digits=15, values=vals)[0, 0]"],
    "hypergeom.multi_loop": ["multi_loop((R(1, 4), R(1, 4)), 0, R(3, 4), radius=R(1, 8), vertices=4, "
                             "orientation='cw')"],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])

# ---- option texts (per option; the docstrings state several in one paragraph)
_VALS = ("parameter values {name or symbol: number} that override those stored in H (symbolic parameters must get "
         "values for the numerics)")
_XY = lambda k: f"the symbol of the {k} variable (default: the symbol {'x' if k == 'first' else 'y'})"
OPTION_TEXT = {
    "hypergeom.horn_series": {
        "base_coefficient": "c_0, the coefficient of z^0 (default 1)",
        "parameters": "the symbols that are parameters (default: every free symbol of the ratios other than the indices)",
        "name": "a display name"},
    "hypergeom.HornSeries": {
        "base": "c_0, the coefficient of z^0 (default 1)",
        "parameters": "the symbols that are parameters (default: every free symbol of the ratios other than the indices)",
        "name": "a display name",
        "values": "numbers for the parameters, used by the numerics (multi_eval, multi_germ, ...)"},
    "hypergeom.PfaffianSystem": {
        "basis": "the standard monomials theta^s of the basis Y_s = theta^s F",
        "B": "the theta-form matrices (theta_i Y = B[i] Y)",
        "parameters": "the parameter symbols of the matrices"},
    "hypergeom.MultiGerm": {
        "trust": "the trust label (multi_germ and multi_continue set 'numerically_enclosed')",
        "trace": "the log of the steps that produced the germ (series point, segments, precision)",
        "restricted": "for a point on a singular component through the origin: the data of the restricted system on "
                      "that line (None otherwise); such a germ cannot be continued"},
    **{f"hypergeom.appell_f{k}": {"x": _XY("first"), "y": _XY("second")} for k in (1, 2, 3, 4)},
    "hypergeom.lauricella_fd": {
        "variables": "the d variable symbols (default z1, ..., zd)",
        "d": "the number of variables (default: len(b), else len(variables), else 3)"},
    "hypergeom.multi_eval": {
        "values": _VALS,
        "path": "an exact polygon from a point near the origin to the target: the value on that sheet (point may then "
                "be None)"},
    "hypergeom.multi_germ": {"values": _VALS},
    "hypergeom.multi_continue": {"values": _VALS, "digits": "correct digits at the end (default: the germ's digits)"},
    "hypergeom.multi_monodromy": {
        "values": _VALS,
        "germ": "the germ at the base point to carry around the loop (default: the principal germ there), for "
                "`before` and `after`"},
    "hypergeom.multi_transport": {"values": _VALS},
    "hypergeom.multi_loop": {
        "radius": "the radius of the circle around `around` (default, or a radius not smaller than the distance: "
                  "the circle through the base point itself)",
        "vertices": "number of vertices of the circle polygon (default 16)",
        "orientation": "'ccw' (default, positive) or 'cw'"},
    "hypergeom.sheets.same_continuation": {"values": _VALS},
}
for _e in ENTRIES:
    for _k, _v in OPTION_TEXT.get(_e.name, {}).items():
        _o = _e.options.get(_k)
        _e.options[_k] = dict(_o, doc=_v) if isinstance(_o, dict) else _v
del _e

# ---- details and sharper summaries for the shorter records
_MORE_DETAILS = {
    "hypergeom.PfaffianSystem": [
        "Fields `A` (dY/dz_i = A_i Y), `B` (θ-form), `basis`, `variables`, `parameters`, `rank`; methods "
        "`integrability(sign=-1)`, `curvature(i, j)`, `singular_locus()`, `residue(f)`, `residue_at_infinity()`, `gauge(G)`, `substitute(values)`. "
        "Usually obtained from a Horn series (`H.pfaffian()`, horn_pfaffian_system)."],
    "hypergeom.lauricella_fd": [
        "Singular locus: z_i = 0, z_i = 1, z_i = z_j; for d = 2 F_D is Appell's F1. Parameters left out stay "
        "symbolic (a, b1..bd, c); `b` is a list whose entries may be None."],
    "hypergeom.multi_germ": [
        "The series is summed at a scaled point s·point with a certified tail bound, then carried to the point by "
        "Pfaffian transport along the radial segment; points on a component through the origin use the restricted "
        "system. Equivalent to multi_eval(H, point).germ."],
    "hypergeom.MultiGerm": [
        "Fields: `point`, `Y` (balls θ^s F over `basis`), `value` (= Y[0] = F), `path` (exact points from the "
        "series point), `winding` ({component: winding number}, the abelian sheet label), `digits`, `trust`, "
        "`trace` (the steps). Methods `same_class(other)` (equal winding vectors), and for the F1 arrangement "
        "`path_class()` and `same_sheet(other)` (hypergeom.sheets)."],
    "hypergeom.multi_transport": [
        "Y(end) = T Y(start) for every solution vector Y = (θ^s F); each segment must avoid the singular locus "
        "(UnsupportedDomainError otherwise). The result is a BallMatrix."],
    "hypergeom.multi_loop": [
        "Returns a list of exact points: base, then a straight segment to the circle of `radius` around `around` in "
        "coordinate `coordinate`, once around, and back; the other coordinates stay fixed. Use as `path`/`loop` "
        "of multi_continue, multi_monodromy, loop_class."],
    "hypergeom.multi_path": [
        "Points are tuples with one entry per variable; an entry is a number or an exact (re, im) pair of "
        "rationals. Floats are taken at their exact binary values."],
}
_SUMMARIES = {
    "hypergeom.HornSeries": "The Horn series object: operators, Gröbner basis, Pfaffian system, convergence, local "
                            "exponents and resonant loci of a multiple hypergeometric series.",
    "hypergeom.PfaffianSystem": "An integrable Pfaffian system dY/dz_i = A_i Y (from a Horn series or explicit "
                                "matrices).",
    "hypergeom.multi_germ": "The principal germ (certified jet vector and path) of a multivariate Horn function at a "
                            "point.",
    "hypergeom.MultiGerm": "A certified germ of a multivariate Horn function: values θ^s F, path and winding numbers.",
    "hypergeom.multi_transport": "The certified transport matrix of the Pfaffian system of a Horn series along a "
                                 "path.",
    "hypergeom.multi_loop": "A closed exact polygon (lasso) around a singular value in one coordinate, for "
                            "multivariate monodromy.",
    "hypergeom.multi_path": "An exact polygon in C^d for multivariate continuation.",
}
for _e in ENTRIES:
    _e.details = list(_e.details) + _MORE_DETAILS.get(_e.name, [])
    _e.summary = _SUMMARIES.get(_e.name, _e.summary)
del _e

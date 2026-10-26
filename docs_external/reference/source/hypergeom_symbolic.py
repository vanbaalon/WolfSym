"""Reference sources: the symbolic core of the hypergeometric engine (HG-04..HG-06; docs/hypergeom-contract.md):
declarations and θ-annihilators, contiguity and shift reduction, stable parameter recurrences, poles, parameter
Laurent jets and resonant limits."""

from build_reference import entry

G = ["hypergeometric-symbolic"]
SETUP = ("from wolfsymb.hypergeom import *\n"
         "import mpmath\n"
         "a, b, c, z, n, s = symbols('a b c z n s')\n"
         "F = hyper_family([a, b], [c], z)\n")
M = "wolfsymb.hypergeom"

GUIDE = dict(
    name="hypergeometric-symbolic",
    title="Hypergeometric shifts, poles and limits",
    summary="""
The exact layer under the hypergeometric heads: one declaration of a family (its term ratio) generates the
series, the coefficient recurrence, the θ-ODE, local exponents, rank and the exceptional parameter divisors;
contiguity operators reduce any integer shift of the parameters to the jet basis [F, θF] with rational
coefficients, the singular divisor of the path and an exact certificate; three-term parameter recurrences are
propagated in the numerically stable direction (forward, or Olver/Miller for minimal solutions); poles in
parameters are classified, Laurent jets in a parameter have exact coefficients where possible, and resonant
connection formulas (c − a − b or a − b an integer) are expanded as a whole, giving the logarithmic formulas.
All 1331 shifts (m, n, k) ∈ [−5, 5]³ of 2F1 agree with mpmath to 40 digits; resonant limits agree to 100+ digits.
""",
    sections=[
        ("Declarations", ["hypergeom.hyper_family", "hypergeom.annihilator"]),
        ("Shifts", ["hypergeom.hyper_shift_reduce", "hypergeom.contiguous_relation"]),
        ("Stable recurrences", ["hypergeom.hyper_shift_recurrence", "hypergeom.analyse_recurrence",
                                "hypergeom.propagate_recurrence", "hypergeom.hyper_shift_evaluate"]),
        ("Poles and limits", ["hypergeom.hyper_poles", "hypergeom.hyper_laurent", "hypergeom.hyper_parameter_limit"]),
    ],
    tutorial="""
```python
from wolfsymb import *
from wolfsymb.hypergeom import *
a, b, c, z = symbols("a b c z")
F = hyper_family([a, b], [c], z)
annihilator(F)                                   # θ(θ + c - 1) - z(θ + a)(θ + b)
hyper_shift_reduce(F, (2, -1, 3)).coefficients   # F(a+2, b-1; c+3) = r0 F + r1 θF
contiguous_relation(F)                           # DLMF 15.5.11 (up to a factor)
hyper_poles(F, wrt=c).at(0)                      # Pole(1), unless a, b ∈ ℤ≤0
hyper_parameter_limit(hyper_family([a, b], [c], z, regularized=True), {c: 0})   # a b z 2F1~(a+1, b+1; 2; z)
hyper_parameter_limit(F, constraint=c - a - b, value=1).expr(2)                  # the log formula at z = 1
```
""",
)

ALG = """
- Contiguity and the jet basis: the module Q(params)(z)<θ>/(L) with basis θ^k F; elementary operators
  (θ + a_i)F = a_i F(a + e_i), (θ + b_j − 1)F = (b_j − 1)F(b − e_j) (HGE §5.1; DLMF 16.3.1, 15.5); the opposite
  steps by inverting the step matrices off their determinant divisors. Lattice paths by A* with goals
  size / divisors / conditioning.
- Certificates: coefficient identities of the series as rational functions of the index N (all orders) plus
  the coefficients below the order bound; for direct steps also the operator identity A = Q L + R in the Ore
  algebra (wolfsymb.algebra with D = d/dz as a derivation).
- Three-term relations: DLMF 15.5.11-15.5.18 are reproduced and used as cross-checks.
- Stability: W. Gautschi, "Computational aspects of three-term recurrence relations", SIAM Rev. 9 (1967) 24-82;
  F. W. J. Olver, "Numerical solution of second-order linear difference equations", J. Res. NBS 71B (1967)
  111-129; J. C. P. Miller's backward recurrence; Poincaré-Perron characteristic roots.
"""

POLES_ALG = """
- Regularized families: DLMF 15.2.2, 15.2.3_5 (2F1~ at c = −m), 16.2.5; poles counted from the zeros of the
  Pochhammer factors of every series coefficient (terminating upper parameters cut the series).
- Resonant connection formulas: DLMF 15.8.4 (generic), 15.8.10 (c − a − b = m), 15.8.8 (a − b = m at ∞): the
  two parts are expanded in δ with Gamma/polygamma jets (the series engine) for a symbolic index and their
  negative orders shown to cancel after normalising Gamma arguments with integer offsets (HGE §6.2).
- Gauss's sum 2F1(a, b; c; 1) = Γ(c)Γ(c − a − b)/(Γ(c − a)Γ(c − b)) for Re(c − a − b) > 0 (DLMF 15.4.20).
"""

ENTRIES = [
    entry("hypergeom.hyper_family",
          [("hypergeom.hyper_family(upper, lower, z, regularized=False, argument=None)",
            "the declaration of pFq(upper; lower; z): a `Family` that generates the series, recurrence, θ-ODE, "
            "local exponents, rank and divisors.")],
          module=M,
          summary="A hypergeometric family from its parameters (the declaration behind the HG2 functions).",
          details=["`Family.from_ratio(ratio, n, z, t0=..., parameters=...)` declares a user family by its term "
                   "ratio term(n+1)/term(n) = R(n) κ z^m; a ratio that splits into linear factors is a pFq in "
                   "λ κ z^m, and shifts of the declared parameters are contiguity shifts.",
                   "Families stand for heads: the HG2 functions also accept hypergeometric2F1(...) etc. and "
                   "`Family.head()` rebuilds the head.",
                   "`F.coefficient(k)`, `F.series(N)`, `F.recurrence()`, `F.system()`, `F.divisors()`, "
                   "`F.numeric(values, dps)` (mpmath, a non-certified comparator)."],
          setup=SETUP,
          examples={"Basic examples": ["F.series(3)", "F.recurrence()", "F.system().exponents"],
                    "Scope": ["hyper_family([a, b], [c], z, regularized=True).coefficient(1)",
                              "hyper_family([a], [b], z, argument=1 - z).annihilator()",
                              "Family.from_ratio(-z**2/(4*(n + 1)*(n + s + 1)), n, z)"],
                    "Properties and relations": ["[str(d) for d in F.divisors()][:5]"]},
          related=["hypergeom.annihilator", "hypergeometric2F1", "hyper"], guides=G),
    entry("hypergeom.annihilator",
          [("hypergeom.annihilator(F, variable=None)",
            "the θ-operator L (θ = z d/dz) with L F = 0: θ ∏(θ + b_j − 1) − z ∏(θ + a_i) for pFq.")],
          module=M,
          summary="The annihilating θ-operator of a hypergeometric family (HGE §5.1).",
          details=["Returns a `ThetaOperator`: Ore products (`*`), left division (`divmod`, `rem`), `apply(expr)` "
                   "through diff, `apply_series`, `to_d()` (D = d/dz form), `to_algebra()` (an element of the Ore "
                   "algebra), `annihilates(F)` (an exact certificate).",
                   "A user family with Q(−1) ≠ 0 gets θ (Q(θ − 1) − X P(θ)); an argument X = κ z^m uses θ_X = θ_z/m, "
                   "any other argument the chain rule."],
          setup=SETUP,
          examples={"Basic examples": ["annihilator(F)", "annihilator(F).annihilates(F)"],
                    "Scope": ["annihilator(hypergeometric1F1(a, b, z))",
                              "annihilator(hyper_family([a], [b], z**2), variable=z)",
                              "annihilator(hyper_family([1, 1], [2], z)).apply(-log(1 - z)/z)"]},
          algorithms=ALG, related=["hypergeom.hyper_family", "algebra"], guides=G),
    entry("hypergeom.hyper_shift_reduce",
          [("hypergeom.hyper_shift_reduce(F, shift)",
            "F(params + shift) = Σ r_k θ^k F with rational coefficients r_k, the lattice path, its singular "
            "divisor and an exact certificate."),
           ("hypergeom.hyper_shift_reduce(F, shift, basis=[s1, s2])",
            "the same in the basis of two shifted functions.")],
          module=M,
          summary="Reduce an integer parameter shift to the jet basis [F, θF] (HG-05, HGE §5.2).",
          details=["`shift`: a vector (upper then lower parameters), a dict {parameter: k} (declared parameters "
                   "of a user family too) or the target family.",
                   "`divisor`: the parameter loci where a step on the path is singular; `result_divisor`: the poles "
                   "of the coefficients. At numerical parameters (or `values`) the path avoids singular steps, "
                   "with bypasses (`pad`); none available raises SingularShiftOperator.",
                   "`certificate` proves D(z) F' = Σ N_k θ^k F coefficientwise for all orders; "
                   "`operator_certificate` (direct steps) checks A = Q L + R in the Ore algebra.",
                   "`goal`: \"size\", \"divisors\" or \"conditioning\" (needs `z`); `.expr()` with the heads, "
                   "`.evaluate(values, z)`, `.check_numeric(values, z)`."],
          setup=SETUP,
          examples={"Basic examples": ["hyper_shift_reduce(F, (1, 0, 0)).coefficients",
                                       "hyper_shift_reduce(F, (-1, 0, 0))",
                                       "r = hyper_shift_reduce(F, (2, -1, 3), certify=True)\n"
                                       "r.certificate, [str(d) for d in r.divisor][:4]"],
                    "Options": ["hyper_shift_reduce(F, (2, 0, 0), basis=[(0, 0, 0), (1, 0, 0)]).coefficients",
                                "G = hyper_family([Fraction(1, 3), Fraction(2, 7)], [Fraction(4, 3)], z)\n"
                                "len(hyper_shift_reduce(G, (0, 0, 4), goal='conditioning', z=Fraction(1, 10), pad=1).path)",
                                "hyper_shift_reduce(F, (0, 0, 1), values={a: 1, b: 2, c: 3}, avoid=[a - c + 5]).path",
                                "hyper_shift_reduce(G, (5, -5, 5), certify=False).check_numeric(None, Fraction(1, 5))"],
                    "Applications": ["# 2F1(1/3, -7/3; -1/4; 1/3) outside the Euler strip, from the anchor b = 2/3, c = 7/4",
                                     "A = hyper_family([Fraction(1, 3), Fraction(2, 3)], [Fraction(7, 4)], Fraction(1, 3))\n"
                                     "hyper_shift_reduce(A, (0, -3, -2)).expr()"],
                    "Possible issues": ["# b = c: the family has rank 1, F(c + 1) is not in the span of F and θF",
                                        "try:\n    hyper_shift_reduce(hyper_family([Fraction(1, 3), Fraction(2, 3)], "
                                        "[Fraction(2, 3)], z), (0, 0, 1))\nexcept Exception as e:\n    print(type(e).__name__)"]},
          errors={"E_SINGULAR_SHIFT": "every lattice path in the search box crosses a singular contiguity step"},
          algorithms=ALG, related=["hypergeom.contiguous_relation", "hypergeom.hyper_shift_recurrence"], guides=G),
    entry("hypergeom.contiguous_relation",
          [("hypergeom.contiguous_relation(F, shifts=None)",
            "the linear relation with polynomial coefficients among r + 1 contiguous functions (default "
            "a − 1, a, a + 1), certified.")],
          module=M,
          summary="Contiguous relations of a family (DLMF 15.5, 16.3), with an exact certificate.",
          details=["Each shifted function is reduced to the jet basis; the relation is the kernel (signed maximal "
                   "minors), cleared of denominators and content.",
                   "`values`: parameter values for the path planning; `certify=False` skips the certificate."],
          setup=SETUP,
          examples={"Basic examples": ["contiguous_relation(F)",
                                       "contiguous_relation(F, shifts=[(0, 0, -1), (0, 0, 0), (0, 0, 1)])"],
                    "Options": ["contiguous_relation(F, shifts=[(0, -1, 0), (0, 0, 0), (0, 1, 0)], certify=False)",
                                "contiguous_relation(F, values={a: 1, b: 2, c: 3}).certificate"]},
          algorithms=ALG, related=["hypergeom.hyper_shift_reduce"], guides=G),
    entry("hypergeom.hyper_shift_recurrence",
          [("hypergeom.hyper_shift_recurrence(F, direction)",
            "the three-term recurrence A(n) y(n+1) + B(n) y(n) + C(n) y(n−1) = 0 of y(n) = F(params + n·direction).")],
          module=M,
          summary="The parameter recurrence of a rank-2 family in a shift direction.",
          details=["`n`: the index symbol (default n)."],
          setup=SETUP,
          examples={"Basic examples": ["hyper_shift_recurrence(F, (1, 0, 0))"],
                    "Options": ["hyper_shift_recurrence(F, (0, 0, 1), n=symbols('k')[0])"]},
          related=["hypergeom.propagate_recurrence", "hypergeom.analyse_recurrence"], guides=G),
    entry("hypergeom.analyse_recurrence",
          [("hypergeom.analyse_recurrence(rec)",
            "the Poincaré-Perron characteristic data: y(n+1)/y(n) ~ t n^κ (1 + μ/n) per solution class, and "
            "which class is minimal.")],
          module=M,
          summary="Dominant and minimal solutions of a three-term recurrence (HGE §5.4).",
          details=["`decided` is False when both classes grow alike to second order; then no minimal solution is "
                   "claimed."],
          setup=SETUP,
          examples={"Basic examples": ["rec = hyper_shift_recurrence(F, (0, 0, 1))\n"
                                       "analyse_recurrence(rec, values={a: Fraction(1, 3), b: Fraction(1, 2), "
                                       "c: Fraction(3, 4), z: Fraction(1, 10)})"]},
          algorithms=ALG, related=["hypergeom.propagate_recurrence"], guides=G),
    entry("hypergeom.propagate_recurrence",
          [("hypergeom.propagate_recurrence(rec, anchors, target)",
            "y(target) from anchor values in the stable direction: forward for dominant or neutral solutions "
            "(precision raised by the estimated loss), Olver's backward algorithm (checked by Miller) for the "
            "minimal solution.")],
          module=M,
          summary="Stable numerical propagation of a parameter recurrence (HGE §5.4, §12.5).",
          details=["`solution`: \"auto\" decides from the anchors, \"minimal\" needs one anchor, \"dominant\".",
                   "The result carries `method`, `condition` (forward amplification), `digits_lost`, "
                   "`crosscheck` and `explain()`.",
                   "Raises InsufficientBoundaryData (one anchor, solution not minimal) and NoStableRecurrence "
                   "(forward loss above `max_loss` and no decided minimal solution)."],
          setup=SETUP,
          examples={"Basic examples": [
              "G = hyper_family([Fraction(1, 3), Fraction(1, 2)], [Fraction(3, 4)], z)\n"
              "rec = hyper_shift_recurrence(G, (0, 0, 1))\n"
              "mpmath.mp.dps = 50\n"
              "y0 = mpmath.hyp2f1(mpmath.mpf(1)/3, 0.5, 0.75, 0.1); y1 = mpmath.hyp2f1(mpmath.mpf(1)/3, 0.5, 1.75, 0.1)\n"
              "r = propagate_recurrence(rec, {0: y0, 1: y1}, 120, values={z: Fraction(1, 10)}, digits=40)\n"
              "r.method, mpmath.nstr(r.value, 20)"],
                    "Options": ["r = propagate_recurrence(rec, {0: y0}, 60, values={z: Fraction(1, 10)}, solution='minimal', "
                                "digits=30, max_loss=10, nmax=5000)\nr.method"],
                    "Possible issues": ["try:\n    propagate_recurrence(rec, {0: y0}, 10, values={z: Fraction(1, 10)})\n"
                                        "except Exception as e:\n    print(type(e).__name__)"]},
          errors={"E_BOUNDARY_DATA": "one anchor for a solution that is not declared minimal",
                  "E_NO_STABLE_RECURRENCE": "forward recurrence too lossy and no minimal solution decided"},
          algorithms=ALG, related=["hypergeom.hyper_shift_evaluate"], guides=G),
    entry("hypergeom.hyper_shift_evaluate",
          [("hypergeom.hyper_shift_evaluate(F, direction, N)",
            "F(params + N·direction) by the stable recurrence, with anchors from mpmath.")],
          module=M,
          summary="Evaluate a far parameter shift through the stable three-term recurrence.",
          details=["Anchors F and F(params + direction) are computed by mpmath (a non-certified comparator); the "
                   "planner (HG-07) supplies certified anchors."],
          setup=SETUP,
          examples={"Basic examples": [
              "r = hyper_shift_evaluate(F, (1, 0, 0), 60, values={a: Fraction(1, 3), b: Fraction(1, 2), "
              "c: Fraction(3, 4)}, z=Fraction(1, 2), digits=30, solution='auto')\nr.method"]},
          related=["hypergeom.propagate_recurrence"], guides=G),
    entry("hypergeom.hyper_poles",
          [("hypergeom.hyper_poles(F, wrt=c)",
            "the pole families of F in the parameter c; `.at(c0)` classifies a point as Regular, Removable, "
            "Pole(order) or Unknown.")],
          module=M,
          summary="Poles of a hypergeometric family in a parameter (HGE §6.1).",
          details=["Generic statements carry `conditions` (e.g. an upper parameter in ℤ≤0 would cancel the "
                   "pole); a terminating upper parameter removes poles beyond the degree; the regularized family "
                   "is Regular everywhere.",
                   "Simple poles report the residue in closed form: (−1)^K/(K!(K+1)!) ∏(a)_{K+1}/∏'(b)_{K+1} "
                   "z^{K+1} pFq(a+K+1; b'+K+1, K+2; z)."],
          setup=SETUP,
          examples={"Basic examples": ["hyper_poles(F, wrt=c)", "hyper_poles(F, wrt=c).at(0)",
                                       "hyper_poles(F, wrt=c).at(0).residue"],
                    "Scope": ["hyper_poles(hyper_family([-2, b], [c], z), wrt=c).at(-3)",
                              "hyper_poles(hyper_family([a, b], [c, c + 1], z), wrt=c).at(-2)",
                              "hyper_poles(hyper_family([c, b], [c], z), wrt=c).at(-1)"]},
          algorithms=POLES_ALG, related=["hypergeom.hyper_laurent", "hypergeom.hyper_parameter_limit"], guides=G),
    entry("hypergeom.hyper_laurent",
          [("hypergeom.hyper_laurent(F, parameter, around, order=2)",
            "the Laurent jet of F in ε = parameter − around: coefficients (functions of z) with closed forms "
            "where known, exact series and numerical values.")],
          module=M,
          summary="Parameter Laurent jets (HGE §6.1, §6.3).",
          details=["Each coefficient: `closed_form` (residue, value, terminating polynomial, Gauss Γ/ψ/ζ jets at "
                   "z = 1), `series(N)` (exact, the coefficients are rational in ε), `general_term` (symbolic n, "
                   "polygamma), `evaluate(values, z, dps)` (mpmath; a Cauchy integral in the parameter beyond "
                   "|z| < 1)."],
          setup=SETUP,
          examples={"Basic examples": ["jet = hyper_laurent(F, c, 0, order=1)\njet.coefficients",
                                       "jet[-1].series(3)",
                                       "jet.evaluate({a: Fraction(1, 3), b: Fraction(2, 7)}, z=Fraction(1, 2), dps=20)"],
                    "Scope": ["hyper_laurent(hyper_family([a, b], [c], 1), c, a + b + 1, order=1)[1].closed_form"],
                    "Possible issues": ["# 2F1 at z = 1 with Re(c - a - b) <= 0 diverges: no Gauss quotient value",
                                        "try:\n    hyper_laurent(hyper_family([Fraction(1, 3), Fraction(2, 7)], [c], 1), c, "
                                        "Fraction(13, 21), order=0)\nexcept Exception as e:\n    print(type(e).__name__)"]},
          errors={"E_PARAMETER_POLE": "a divergent Gauss sum, or a lower parameter fixed at a pole"},
          algorithms=POLES_ALG, related=["hypergeom.hyper_poles", "hypergeom.hyper_parameter_limit"], guides=G),
    entry("hypergeom.hyper_parameter_limit",
          [("hypergeom.hyper_parameter_limit(F, {c: c0})",
            "the limit at a parameter point: the value, the cancelled series (removable) or the closed form of a "
            "regularized family at a lower pole; ParameterPole for an ordinary function at a pole."),
           ("hypergeom.hyper_parameter_limit(F, constraint=c - a - b, value=m)",
            "2F1 near z = 1 at the resonance c − a − b = m, the connection formula expanded as a whole "
            "(logarithms); `constraint=b - a` for z = ∞.")],
          module=M,
          summary="Parameter limits, regularization and resonant limits (HGE §6.1-6.2, §12.2).",
          details=["The ordinary function is never replaced silently by the regularized one.",
                   "`at=1` / `at=oo` with values on the resonant locus, `order` > 0 for higher δ-coefficients; "
                   "`ResonantLimit.term(K)`, `.expr(N)`, `.evaluate(z, values, dps)`, "
                   "`has_valid_combined_laurent_expansion` (the negative δ-orders cancel identically).",
                   "`approach=\"analytic\"` and `branch=\"principal\"` are the only implemented choices."],
          setup=SETUP,
          examples={"Basic examples": ["hyper_parameter_limit(hyper_family([a, b], [c], z, regularized=True), {c: 0})",
                                       "hyper_parameter_limit(hyper_family([c, b], [c], z), {c: -1}).series(3)"],
                    "Scope": ["lim = hyper_parameter_limit(F, constraint=c - a - b, value=1)\nlim.term(1)",
                              "hyper_parameter_limit(F, {c: a + b}, at=1, order=1).has_valid_combined_laurent_expansion",
                              "lim = hyper_parameter_limit(F, constraint=b - a, value=2, approach='analytic', branch='principal')\n"
                              "lim.evaluate(z=-3, values={a: Fraction(1, 3), c: Fraction(2, 7)}, dps=20)"],
                    "Possible issues": ["try:\n    hyper_parameter_limit(F, {c: 0})\nexcept Exception as e:\n"
                                        "    print(type(e).__name__)"]},
          errors={"E_PARAMETER_POLE": "the ordinary function has a pole at the point",
                  "E_RESONANCE": "poles.connection_formula at a resonant point (use the resonant limit)"},
          algorithms=POLES_ALG, related=["hypergeom.hyper_poles", "hypergeom.hyper_laurent"], guides=G),
]

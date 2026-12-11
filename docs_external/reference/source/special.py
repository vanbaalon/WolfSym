"""Reference sources: η-functions, multiple zeta values, polylogarithms, integer relations."""

from build_reference import entry

SETUP = "u = symbol('u')\nE = EtaAlgebra(u)\n"

GUIDE = dict(
    name="eta-zeta",
    title="η-functions, zeta values and polylogarithms",
    summary="""
The special functions of weak-coupling Quantum Spectral Curve computations: the η-functions
(nested sums with shifted arguments) and their algebra, multiple zeta values and Euler sums with
exact reduction to a basis, harmonic and multiple polylogarithms in certified ball arithmetic, and
integer-relation discovery with explicit trust levels.
""",
    sections=[
        ("η-functions", ["eta", "EtaAlgebra", "EtaAlgebra.canonical", "EtaAlgebra.shift", "EtaAlgebra.product",
                         "EtaAlgebra.diff", "EtaAlgebra.Sigma", "EtaAlgebra.large_u", "EtaAlgebra.small_u",
                         "EtaAlgebra.terms", "EtaAlgebra.summary", "EtaAlgebra.check_numeric", "eta.stuffle"]),
        ("Exact η-series packets", ["EtaAlgebra.taylor", "EtaAlgebra.laurent", "EtaAlgebra.depth_plan",
                                    "EtaAlgebra.from_coefficients", "EtaAlgebra.zhukovsky", "eta.EtaSeries"]),
        ("Multiple zeta values and Euler sums", ["zeta", "mzv", "zeta_reduce", "zeta_basis", "eta.zeta_reduce_check",
                                                 "eta.zeta_stats", "eta.zeta_max_weight", "eta.set_zeta_max_weight",
                                                 "eta.set_zeta_table_builds", "eta.zeta_tables_cached"]),
        ("Single-valued and motivic MZVs", ["mzv_motivic.zeta_sv", "mzv_motivic.zeta_sv_expand", "mzv_motivic.to_zeta_sv",
                                            "mzv_motivic.zeta_sv_numeric", "mzv_motivic.is_single_valued",
                                            "mzv_motivic.zeta_sv_generators", "mzv_motivic.zeta_derivative",
                                            "mzv_motivic.zeta_coaction", "mzv_motivic.zeta_f_alphabet",
                                            "mzv_motivic.from_f_alphabet"]),
        ("Polylogarithms", ["hpl", "mpl", "polylog.mzv", "polylog.euler_sum", "polylog.mzv_batch",
                            "polylog.mzv_method", "polylog.hpl", "polylog.hpl_batch", "polylog.G",
                            "polylog.G_batch", "polylog.mzv_dual", "polylog.mzv_letters", "polylog.stuffle",
                            "polylog.shuffle", "polylog.clear_cache"]),
        ("Integer relations", ["relations.find_integer_relation", "relations.check_relation",
                               "relations.prove_relation", "relations.identify"]),
    ],
    tutorial="""
```python
from wolfsymb import *
u = symbol("u")
E = EtaAlgebra(u)                                # Sigma inverts F(u + I) - F(u), as in QSCWeakCoupling2.m
E.canonical(eta(u, 2) * eta(u, 3))               # quasi-shuffle: eta(u,2,3) + eta(u,3,2) + eta(u,5)
E.Sigma(u**2 * eta(u, 3))                        # closed form, rational part without constant term
E.large_u(eta(u, 2, 1), order=8)                 # asymptotic series in 1/u
E.small_u(eta(u, 3, 2), order=2)                 # Laurent series, MZVs in the Data Mine basis
E.taylor([3, 2], 1, 4)                           # exact packet of eta(u + I, 3, 2) through u^4 (C++)
E.depth_plan(eta(u, 2) * eta(u + I, 3), 2)       # eta(u, 2) to u^2, eta(u + I, 3) to u^4
s = E.laurent(eta(u, 2) * eta(u + I, 3) / (1 + u * eta(u + I, 2)), 4, max_weight=9)
s.coefficients()                                 # truncated products and quotients, weight <= 9
zeta_reduce(zeta(3, 5))                          # zeta(3)*zeta(5) - pi^8/9450 - zeta(5, 3)
zeta_reduce(zeta(1, 2), regularization="stuffle")   # EulerGamma*pi^2/6 - 2*zeta(3)
from wolfsymb.mzv_motivic import *
zeta_sv_expand(zeta_sv(5, 3))                    # -10*zeta(3)*zeta(5)   (Brown's zeta_sv(3,5))
to_zeta_sv(4 * zeta(3)**2 + 6 * zeta(7))         # zetaSV(3)^2 + 3*zetaSV(7)
zeta_derivative(zeta(5, 3), 5)                   # -5*zeta(3): Brown's derivation d_5
zeta_f_alphabet(zeta(5, 3))                      # -5*fWord(5, 3)
from wolfsymb.relations import identify
identify(zeta(4, 2), [zeta(3)**2, pi**6], digits=60)   # candidate by LLL, proved by zeta_reduce
```
""",
)

ETA_DEF = r"""
For integer indices $s_j \ne 0$ with twists $z_j = \operatorname{sign}(s_j)$,

$$\eta_{s_1,\ldots,s_k}(u) = \sum_{n_1 > n_2 > \cdots > n_k \ge 0} \prod_{j=1}^{k} \frac{z_j^{\,n_j}}{(u + i n_j)^{|s_j|}},\qquad \eta_{\varnothing}(u) = 1 .$$

The sum converges unless $s_1 = 1$. Words starting with $1$ are regularised by dropping $\log N$
from the truncated sums, so that $\eta_1(u) = i\,\psi(-iu)$, and words with leading ones are
polynomials in $\eta_1$ (quasi-shuffle). Shift relation, with $Z_w = \prod_j z_j$ and $w'$ the word
without its last letter:

$$\eta_w(u) = Z_w\,\eta_w(u+i) + Z_{w'}\,u^{-|s_k|}\,\eta_{w'}(u+i).$$
"""

MOTSETUP = "from wolfsymb.mzv_motivic import *\n"
SV_CREDITS = """F. Brown, *Single-valued motivic periods and multiple zeta values*, Forum Math. Sigma 2 (2014),
[arXiv:1309.5309](https://arxiv.org/abs/1309.5309); O. Schnetz, *Graphical functions and single-valued multiple
polylogarithms*, Commun. Number Theory Phys. 8 (2014), [arXiv:1302.6445](https://arxiv.org/abs/1302.6445)."""
MOT_CREDITS = """F. Brown, *Mixed Tate motives over Z*, Ann. of Math. 175 (2012), [arXiv:1102.1312](https://arxiv.org/abs/1102.1312);
F. Brown, *On the decomposition of motivic multiple zeta values* (2012), [arXiv:1102.1310](https://arxiv.org/abs/1102.1310);
A. B. Goncharov, *Galois symmetries of fundamental groupoids and noncommutative geometry*, Duke Math. J. 128 (2005)."""

ETA_CREDITS = """
- η-functions in weak-coupling QSC: C. Marboe, D. Volin, *Quantum spectral curve as a tool for a
  perturbative quantum field theory*, Nucl. Phys. B 899 (2015), [arXiv:1411.4758](https://arxiv.org/abs/1411.4758);
  N. Gromov, *Introduction to the spectrum of N = 4 SYM and the quantum spectral curve* (2017),
  [arXiv:1708.03648](https://arxiv.org/abs/1708.03648). Conventions follow the prototype package
  `QSCWeakCoupling2.m` (N. Gromov and collaborators).
- Quasi-shuffle algebra: M. E. Hoffman, *Quasi-shuffle products*, J. Algebraic Combin. 11 (2000),
  [arXiv:math/9907173](https://arxiv.org/abs/math/9907173).
- Nested-sum algorithms: S. Moch, P. Uwer, S. Weinzierl, *Nested sums, expansion of transcendental
  functions and multi-scale multi-loop integrals*, J. Math. Phys. 43 (2002), [arXiv:hep-ph/0110083](https://arxiv.org/abs/hep-ph/0110083).
"""

MZV_DEF = r"""
$$\zeta(s_1,\ldots,s_k) = \sum_{n_1 > \cdots > n_k \ge 1} \prod_{j=1}^{k} \frac{\sigma_j^{\,n_j}}{n_j^{|s_j|}},\qquad \sigma_j = \operatorname{sign}(s_j),$$

with weight $|s_1| + \cdots + |s_k|$ and depth $k$; negative indices give alternating (Euler)
sums. The sum converges unless $s_1 = 1$.
"""

REDUCE_CREDITS = """
- Relations: K. Ihara, M. Kaneko, D. Zagier, *Derivation and double shuffle relations for multiple
  zeta values*, Compositio Math. 142 (2006), [doi:10.1112/S0010437X0500182X](https://doi.org/10.1112/S0010437X0500182X);
  M. E. Hoffman, *Quasi-shuffle products* (2000).
- Basis, doubling and generalised doubling relations for Euler sums, and the reference tables
  (used as a golden test through weight 13): J. Blümlein, D. J. Broadhurst, J. A. M. Vermaseren,
  *The Multiple Zeta Value Data Mine*, Comput. Phys. Commun. 181 (2010), [arXiv:0907.2557](https://arxiv.org/abs/0907.2557).
- Dimensions: D. Zagier (conjecture), F. Brown, *Mixed Tate motives over Z*, Ann. Math. 175 (2012)
  (upper bound), [arXiv:1102.1312](https://arxiv.org/abs/1102.1312); Euler sums: D. J. Broadhurst,
  P. Deligne (Fibonacci dimensions).
- Linear algebra: online sparse echelon form modulo 62-bit primes (FLINT), CRT and rational
  reconstruction, exact verification over Q.
"""

POLYLOG_CREDITS = """
- Hölder convolution: J. M. Borwein, D. M. Bradley, D. J. Broadhurst, P. Lisoněk, *Special values of
  multiple polylogarithms*, Trans. AMS 353 (2001), [arXiv:math/9910045](https://arxiv.org/abs/math/9910045).
- Double tails: P. Akhilesh, *Double tails of multiple zeta values*, J. Number Theory 170 (2017);
  *Multiple zeta values and multiple Apéry-like sums*, J. Number Theory 226 (2021),
  [arXiv:2105.12156](https://arxiv.org/abs/2105.12156).
- Multiple polylogarithms: J. Vollinga, S. Weinzierl, *Numerical evaluation of multiple
  polylogarithms*, Comput. Phys. Commun. 167 (2005), [arXiv:hep-ph/0410259](https://arxiv.org/abs/hep-ph/0410259).
- Harmonic polylogarithms: E. Remiddi, J. A. M. Vermaseren, Int. J. Mod. Phys. A 15 (2000),
  [arXiv:hep-ph/9905237](https://arxiv.org/abs/hep-ph/9905237); branch conventions as in D. Maître,
  *HPL, a Mathematica implementation of the harmonic polylogarithms* (2006), [arXiv:hep-ph/0507152](https://arxiv.org/abs/hep-ph/0507152).
- Ball arithmetic: FLINT/Arb, F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius
  interval arithmetic*, IEEE Trans. Comput. 66 (2017), [arXiv:1611.02831](https://arxiv.org/abs/1611.02831).
"""

ETA_REL = ["EtaAlgebra", "EtaAlgebra.Sigma", "EtaAlgebra.large_u", "EtaAlgebra.small_u", "zeta", "zeta_reduce"]

ENTRIES = [
    entry("eta", [("eta(u, s1, ..., sk)", "the η-function η_{s1,…,sk}(u); a negative index is a twisted (alternating) slot."),
                  ("eta(u)", "is 1.")],
          details=[
              "`eta` builds an expression; it is not evaluated symbolically except for exact L0 rules: "
              "`eta(u)` = 1 and `eta(I, w)` = I^(−|w|) ζ_w (with the product of the twists).",
              "The argument can be any expression; the η-algebra (`EtaAlgebra`) requires the variable plus a Gaussian rational shift.",
              "`diff` uses ∂η_w = −Σⱼ |sⱼ| η_{w+eⱼ} (the twist is kept).",
              "`series` expands η at u → ∞ (exact Euler–Maclaurin / Boole coefficients, cached per word), "
              "at the poles u = −i n (shift relation first) and elsewhere by Taylor coefficients (MZVs at u = i m).",
              "`evaluate(..., backend=\"arb\")`: depth 1 through the Hurwitz zeta function (rigorous); deeper words by "
              "shifting to a large argument and summing the asymptotic series (the tail is estimated: `certified` is False).",
              "In Mathematica syntax the head is `eta[u, s1, ..., sk]`; in the prototype it is `η[{z..},{s..}][u]`.",
          ],
          definition=ETA_DEF,
          setup=SETUP,
          examples={
              "Basic examples": ["eta(u, 2, 1)", "eta(I, 3, 2)", "diff(eta(u, 2, 1), u)",
                                 "evaluate(eta(Fraction(1, 3) + I/5, 2, 1), backend='arb', digits=20)"],
              "Scope": ["# A negative index is a twist -1 in that slot (alternating sums):",
                        "eta(I, -1)", "series(eta(u, 2), u, oo, 5)", "series(eta(u, 2), u, 0, 1)",
                        "# Divergent words are polynomials in eta(u, 1) = I psi(-I u):",
                        "series(eta(u, 1), u, oo, 3)"],
              "Properties and relations": ["# The shift relation holds identically:",
                                           "E.canonical(eta(u, 2, 1) - eta(u + I, 2, 1) - eta(u + I, 2)/u)",
                                           "# The quasi-shuffle product:",
                                           "E.canonical(eta(u, 2) * eta(u, 3))"],
              "Possible issues": ["# eta(u, 1, ...) has no value at u = I (the zeta value diverges); the expression stays unevaluated:",
                                  "eta(I, 1, 2)"],
          },
          algorithms=ETA_CREDITS,
          related=["EtaAlgebra", "zeta", "mzv", "eta.stuffle", "EtaAlgebra.large_u"],
          guides=["eta-zeta"]),

    entry("EtaAlgebra", [("EtaAlgebra(u)", "the algebra of rational functions of u times η-functions of u + c, with canonical forms, products, shifts, derivatives and Σ."),
                         ("EtaAlgebra(u, convention=\"C1\")", "uses ETA-1's Σ convention (inverse of F(u) − F(u + i)).")],
          details=[
              "Elements are ordinary expressions; every method returns an expression in canonical form.",
              "Canonical form: each shift c is reduced to its class base point Re c + i·frac(Im c) by the shift relation; "
              "products within a class are linearised by the quasi-shuffle product; products across classes stay products; "
              "coefficients are rational functions in partial-fraction form (poles at Gaussian rational points).",
              "Conventions: `E.conventions` lists them. The default \"QSCWeakCoupling\" matches the prototype `QSCWeakCoupling2.m`.",
          ],
          definition=ETA_DEF,
          setup=SETUP,
          examples={
              "Basic examples": ["E = EtaAlgebra(u)\nE.canonical(eta(u + 2*I, 2))", "E.conventions['sigma']"],
              "Scope": ["E.canonical(eta(u + 3*I/2, 2) * eta(u, 3))", "E.summary(eta(u, 2) * eta(u + I/2, 3) * eta(u, 1))"],
          },
          algorithms=ETA_CREDITS,
          related=["eta", "EtaAlgebra.canonical", "EtaAlgebra.Sigma", "EtaAlgebra.shift", "EtaAlgebra.product"],
          guides=["eta-zeta"]),

    entry("EtaAlgebra.canonical", [("E.canonical(f)", "the canonical form of an expression built from rational functions of u and η-functions.")],
          details=["Integer shifts are removed, products in one shift class are linearised (quasi-shuffle), coefficients are put in partial fractions.",
                   "Two expressions are equal as functions exactly when their canonical forms are identical (assuming the η-words are linearly independent over rational functions)."],
          setup=SETUP,
          examples={"Basic examples": ["E.canonical(eta(u, 2) * eta(u, 3))", "E.canonical(eta(u + I, 2, 1))"],
                    "Scope": ["E.canonical((eta(u, -2) + 1/u)**2)", "E.canonical(eta(u + I/2, 2) / (u + I/2 + 2*I))"]},
          related=["EtaAlgebra", "EtaAlgebra.shift", "EtaAlgebra.product"], guides=["eta-zeta"]),

    entry("EtaAlgebra.shift", [("E.shift(f, d)", "F(u + d) in canonical form, for a Gaussian rational d.")],
          details=["Equivalent to substituting u → u + d and taking the canonical form, but works directly on the representation."],
          setup=SETUP,
          examples={"Basic examples": ["E.shift(eta(u, 2), I)", "E.shift(eta(u, 2, 1), -I)"],
                    "Properties and relations": ["E.shift(E.shift(eta(u, 3, 1) * u, 2*I), -2*I) == E.canonical(eta(u, 3, 1) * u)"]},
          related=["EtaAlgebra.canonical", "EtaAlgebra.Sigma"], guides=["eta-zeta"]),

    entry("EtaAlgebra.product", [("E.product(f, g)", "the canonical form of f·g (quasi-shuffle within each shift class).")],
          setup=SETUP,
          examples={"Basic examples": ["E.product(eta(u, 2), eta(u, 3))", "E.product(eta(u, -1), eta(u, -1))"]},
          algorithms="Memoised quasi-shuffle on word pairs (Hoffman 2000); indices add and twists multiply when letters merge.",
          related=["eta.stuffle", "EtaAlgebra.canonical"], guides=["eta-zeta"]),

    entry("EtaAlgebra.diff", [("E.diff(f)", "the derivative dF/du in canonical form.")],
          setup=SETUP,
          examples={"Basic examples": ["E.diff(eta(u, 2, 1))", "E.diff(u**2 * eta(u, -2))"]},
          related=["eta", "EtaAlgebra.canonical"], guides=["eta-zeta"]),

    entry("EtaAlgebra.Sigma", [("E.Sigma(f)", "Σ[F], the inverse of the difference operator: `Σ[F](u + i) − Σ[F](u) = F(u)` (default convention)."),
                               ("EtaAlgebra(u, convention=\"C1\").Sigma(f)", "inverts F(u) − F(u + i) instead.")],
          details=["Closed form: Bernoulli polynomials for polynomial parts (Euler polynomials when the total twist is −1), "
                   "new η-words for poles, summation by parts for polynomial × η.",
                   "Zero-mode: the purely rational part of the result has no constant term at u = ∞, so the result does not depend on how the input is written.",
                   "Poles must lie on the lattice of the word's shift class; products of words from different classes are not summed."],
          definition=r"With the default convention, $\Sigma[F]\,(u+i) - \Sigma[F]\,(u) = F(u)$; e.g. $\Sigma[u^{-s}] = -\eta_s(u)$ and $\Sigma[u^{-t}\eta_w(u+i)] = -Z_w\,\eta_{w,(t,Z_w)}(u)$.",
          setup=SETUP,
          examples={"Basic examples": ["E.Sigma(1/u**2)", "E.Sigma(u**2)", "E.Sigma(eta(u + I, 2)/u**3)"],
                    "Scope": ["E.Sigma(u * eta(u, 2))", "E.Sigma(eta(u, -2)/u**2)", "E.Sigma(eta(u, 2)/(u + 2*I))"],
                    "Properties and relations": ["F = u**3 * eta(u, 3, 2)\nS = E.Sigma(F)\nE.canonical(E.shift(S, I) - S - F)"],
                    "Possible issues": ["# raises: products of words at different shift classes are not summed\nE.Sigma(eta(u, 2) * eta(u + I/2, 2))"]},
          algorithms=ETA_CREDITS + "\n- Summation by parts and the twisted zero-mode follow the prototype `QSCWeakCoupling2.m`; results are checked against it on random inputs (tests/differential/eta_proto).",
          related=["EtaAlgebra", "EtaAlgebra.shift", "eta"], guides=["eta-zeta"]),

    entry("EtaAlgebra.large_u", [("E.large_u(f, order=n)", "the asymptotic series of f at u → ∞ through u^(−n).")],
          details=["η-words are expanded with exact coefficients from the Euler–Maclaurin operator (Boole's formula for total twist −1), cached per word; "
                   "products and rational coefficients go through the lazy series engine.",
                   "Divergent words bring log u (η₁ ~ i log u + π/2 + …)."],
          definition=r"$\Sigma[f] = -\Big[(i\partial)^{-1} f - \tfrac12 f + \sum_{k\ge1} \frac{B_{2k}}{(2k)!}(i\partial)^{2k-1} f\Big]$ on series in $1/u$ (C1 orientation).",
          setup=SETUP,
          examples={"Basic examples": ["E.large_u(eta(u, 2), order=5)", "E.large_u(eta(u, 2, 1), order=6)"],
                    "Scope": ["E.large_u(eta(u, -1), order=4)", "E.large_u(eta(u, 1, 2), order=3)",
                              "E.large_u(eta(u, 2) * eta(u + I/2, 2) / (u + 1), order=6)"]},
          algorithms=ETA_CREDITS,
          related=["series", "EtaAlgebra.small_u", "eta"], guides=["eta-zeta"]),

    entry("EtaAlgebra.small_u", [("E.small_u(f, order=n)", "the Laurent series at u = 0 through u^n, with zeta values reduced to the Data Mine basis."),
                                 ("E.small_u(f, order=n, at=a, reduce=False, even_basis=\"zeta\")", "expands at a, keeps raw MZVs, or writes ζ(2) instead of π²/6.")],
          details=["Near a lattice point, η_w(u) = Z_w η_w(u + i) + Z_{w'} u^(−|s_k|) η_{w'}(u + i); the regular parts have Taylor coefficients in MZVs (Euler sums for twisted words)."],
          setup=SETUP,
          examples={"Basic examples": ["E.small_u(eta(u, 2), order=1)", "E.small_u(eta(u, 3, 2), order=1)"],
                    "Options": ["E.small_u(eta(u, 2), order=1, even_basis='zeta')", "E.small_u(eta(u, 3, 2), order=0, reduce=False)",
                                "E.small_u(eta(u, 2), order=1, at=-I)"],
                    "Scope": ["E.small_u(eta(u, -2, 1), order=1)"]},
          related=["EtaAlgebra.large_u", "zeta_reduce", "series"], guides=["eta-zeta"]),

    entry("EtaAlgebra.taylor", [("E.taylor(w, m, n)", "η_w(u + i m) at u = 0 through u^n as an exact EtaSeries, for any integer m (poles included for m ≤ 0)."),
                                ("E.taylor(w, m, n, reduce=False, max_weight=c)", "keeps unreduced MZVs, or drops terms of MZV weight > c.")],
          details=["Computed in C++ from the shift relation and the lattice values η_w(i m): no generic series expansion. The coefficient of u^n of η_w(u + i) is homogeneous of MZV weight |w| + n.",
                   "Reduced series are cached per algebra, so repeated requests are free."],
          setup=SETUP,
          examples={"Basic examples": ["E.taylor([3, 2], 1, 2).coefficients()", "s = E.taylor([2], 0, 2)\n(s.valuation, s.coefficients())"],
                    "Options": ["E.taylor([3, 2], 1, 2, reduce=False).coefficients()", "E.taylor([3], 1, 4, max_weight=5).coefficients()"]},
          related=["EtaAlgebra.laurent", "EtaAlgebra.small_u", "eta.EtaSeries"], guides=["eta-zeta"]),

    entry("EtaAlgebra.laurent", [("E.laurent(f, n)", "the exact Laurent series of f at u = 0 through u^n; f is built from rational functions of u, eta(u + I m, ...), exp, log and integer powers."),
                                 ("E.laurent(f, n, reduce=False, max_weight=c)", "keeps MZVs unreduced, or drops terms of weight > c after every product.")],
          details=["Each η factor is expanded only as deep as the poles of its co-factors require (see depth_plan); products, quotients, exp and log are truncated series operations in C++, products in parallel.",
                   "Reduce early: unreduced products cannot cancel through MZV relations and grow quickly.",
                   "An unsupported function of u raises an error; it is never ignored."],
          setup=SETUP,
          examples={"Basic examples": ["E.laurent(eta(u, 2) * eta(u + I, 3), 1).coefficients()",
                                       "E.laurent(1 / (1 + u * eta(u + I, 2)), 3).coefficients()"],
                    "Options": ["E.laurent(eta(u, 2) * eta(u + I, 3), 2, max_weight=6).coefficient(2)",
                                "E.laurent(eta(u, 2) * eta(u + I, 3, 2), 0, reduce=False).reduce().coefficients()"],
                    "Scope": ["E.laurent(exp(u * eta(u + I, 3)), 3).coefficients()", "E.laurent(log(1 + u**2 * eta(u, 2)), 3).coefficients()"]},
          related=["EtaAlgebra.depth_plan", "EtaAlgebra.taylor", "eta.EtaSeries"], guides=["eta-zeta"]),

    entry("EtaAlgebra.depth_plan", [("E.depth_plan(f, n)", "how deep each eta(u + I m, w) in f must be expanded for the coefficient of u^n of f, without computing."),
                                    ("E.depth_plan(f, n, max_weight=c)", "lowers the depth of η_w(u + i) to c − |w|.")],
          details=["For a product each factor is needed through n minus the valuations of its co-factors; for an integer power k, through n − (k − 1) v. η_w(u + i m) has valuation −max{|s_j| : k − j ≤ −m} for m ≤ 0.",
                   "\"exact\" is False when a negative power of a sum containing η was planned with an estimated valuation."],
          setup=SETUP,
          examples={"Basic examples": ["E.depth_plan(eta(u, 2) * eta(u + I, 3), 2)"],
                    "Options": ["E.depth_plan(eta(u, 2) * eta(u + I, 3), 2, max_weight=5)['entries']"]},
          related=["EtaAlgebra.laurent"], guides=["eta-zeta"]),

    entry("EtaAlgebra.from_coefficients", [("E.from_coefficients(v, [c0, c1, ...])", "the EtaSeries c0 u^v + c1 u^(v+1) + … , exact modulo u^(v + len).")],
          setup=SETUP,
          examples={"Basic examples": ["s = E.from_coefficients(0, [1, zeta(3), 0])\n(s * s).coefficients()"]},
          related=["eta.EtaSeries", "EtaAlgebra.zhukovsky"], guides=["eta-zeta"]),

    entry("EtaAlgebra.zhukovsky", [("E.zhukovsky([f0, f1, ...], K)", "the series in w of [h^k] Σ_r h^r f_r(w + h/w) for k = 0..K, from the series f_r(w).")],
          details=["[h^k w^m] = Σ_l binomial(m + 2l, l) [w^(m+2l)] f_(k−l), generalised binomials for negative powers; exact where every contributing f_r is known."],
          setup=SETUP,
          examples={"Basic examples": ["g = E.zhukovsky([E.from_coefficients(2, [1, 0, 0, 0, 0]), E.from_coefficients(0, [0] * 7)], 1)\ng[1].coefficient(0)"],
                    "Options": ["f = [E.taylor([3], 1, 6), E.taylor([2], 1, 6)]\n[g.coefficients() for g in E.zhukovsky(f, 1, max_weight=4)]"]},
          related=["EtaAlgebra.from_coefficients"], guides=["eta-zeta"]),

    entry("eta.EtaSeries", module="wolfsymb.eta", usage=[("s * t, s + t, s - t, s / t, s ** k", "truncated arithmetic of exact Laurent series in u with MZV coefficients."),
                            ("s.inv(), s.log(), s.exp(), s.reduce(), s.weight_filter(c), s.truncate(e), s.times_power(k)", "inverse, log, exp, reduction to the Data Mine basis, weight filter, truncation, multiplication by u^k."),
                            ("s.valuation, s.end, s.coefficients(), s.coefficient(k), s.check(w, m)", "the known range, the coefficients, and the exactness self-check against Arb.")],
          details=["Coefficients are polynomials over Q(i) in MZVs, γ_E and other u-free atoms, held in C++; the series is exact modulo u^end.",
                   "check(w, m) compares with a Cauchy integral of η_w(u + i m) evaluated with Arb: about 10^-digits when exact."],
          setup=SETUP,
          examples={"Basic examples": ["s = E.taylor([2], 0, 3)\n(s * s).coefficients()", "E.taylor([3, 2], 1, 3).check([3, 2], 1)"],
                    "Options": ["from wolfsymb.eta import EtaSeries\n# products of a series made with max_weight drop terms above it\ns = EtaSeries(E.taylor([3], 1, 4)._p, max_weight=5)\n(s * s).coefficients()"]},
          related=["EtaAlgebra.taylor", "EtaAlgebra.laurent"], guides=["eta-zeta"]),

    entry("EtaAlgebra.terms", [("E.terms(f)", "the canonical form as a list of (coefficient, [(shift, word), …]).")],
          setup=SETUP,
          examples={"Basic examples": ["E.terms(eta(u, 2) * eta(u + I/2, 3) + u)"]},
          related=["EtaAlgebra.summary", "EtaAlgebra.canonical"], guides=["eta-zeta"]),

    entry("EtaAlgebra.summary", [("E.summary(f)", "a size report: terms, distinct words, maximal weight and depth, shift classes.")],
          setup=SETUP,
          examples={"Basic examples": ["E.summary(E.canonical(eta(u, 1, 2, 3) * eta(u, 2, 2)))"]},
          related=["EtaAlgebra.terms"], guides=["eta-zeta"]),

    entry("EtaAlgebra.check_numeric", [("E.check_numeric(lhs, rhs=0, points=3, digits=30)", "the largest relative difference of lhs and rhs at random complex points (ball arithmetic).")],
          details=["Numerical evidence, not a proof: deeper η-words are evaluated from asymptotic series with an estimated tail."],
          setup=SETUP,
          examples={"Basic examples": ["E.check_numeric(eta(u, 2) * eta(u, 3), E.canonical(eta(u, 2) * eta(u, 3)))"]},
          related=["evaluate", "EtaAlgebra.canonical"], guides=["eta-zeta"]),

    entry("eta.stuffle", [("stuffle(a, b)", "the quasi-shuffle (stuffle) product of two words, as {word: multiplicity}.")],
          module="wolfsymb.eta",
          details=["Same product for η-words and for multiple zeta values; negative letters are twisted and multiply when letters merge."],
          definition=r"$(a\,w) * (b\,v) = a\,(w * b v) + b\,(a w * v) + (a \oplus b)\,(w * v)$, with $(s,z)\oplus(t,y) = (s+t, zy)$.",
          setup="from wolfsymb.eta import stuffle\n",
          examples={"Basic examples": ["stuffle([2], [3])", "stuffle([2, 1], [-2])"]},
          algorithms="M. E. Hoffman, *Quasi-shuffle products* (2000), [arXiv:math/9907173](https://arxiv.org/abs/math/9907173).",
          related=["EtaAlgebra.product", "polylog.stuffle", "polylog.shuffle"], guides=["eta-zeta"]),

    entry("zeta", [("zeta(s)", "the Riemann zeta function ζ(s)."),
                   ("zeta(s1, s2, ..., sk)", "the multiple zeta value ζ(s₁,…,s_k) (k ≥ 2); a negative index is an alternating slot.")],
          details=["`zeta(s)` with one argument is always the Riemann function (also for negative s); a depth-1 alternating sum is `mzv(-s)`.",
                   "Multiple zeta values are stored as the head `mzv` and printed `zeta(...)`; in Mathematica syntax they are `MZV[...]`.",
                   "Values: `evaluate(..., backend=\"arb\")` (certified, see `polylog.mzv`); exact reduction: `zeta_reduce`."],
          definition=MZV_DEF,
          examples={"Basic examples": ["zeta(3)", "zeta(3, 2)", "evaluate(zeta(2, 1), backend='arb', digits=25)"],
                    "Scope": ["zeta(-1)", "zeta(-2, 1)", "to_mathematica(zeta(5, 3))", "series(zeta(1 + symbol('e')), symbol('e'), 0, 2)"],
                    "Properties and relations": ["zeta_reduce(zeta(2, 1))", "zeta_reduce(zeta(4))"]},
          algorithms=POLYLOG_CREDITS,
          related=["mzv", "zeta_reduce", "polylog.mzv", "eta"], guides=["eta-zeta"]),

    entry("mzv", [("mzv(s1, ..., sk)", "the multiple zeta value or Euler sum with indices s (negative = alternating slot); depth 1 keeps the alternating meaning.")],
          details=["`mzv(-1)` is the alternating sum Σ (−1)ⁿ/n = −log 2, unlike `zeta(-1)` (the Riemann value −1/12).",
                   "`mzv(s)` with a single positive index is `zeta(s)`."],
          definition=MZV_DEF,
          examples={"Basic examples": ["mzv(-1)", "mzv(3, 2)", "evaluate(mzv(-1), backend='arb', digits=20)"],
                    "Properties and relations": ["zeta_reduce(mzv(-1))", "zeta_reduce(mzv(-2, 1))", "zeta(-1) == mzv(-1)"]},
          related=["zeta", "zeta_reduce", "polylog.euler_sum"], guides=["eta-zeta"]),

    entry("zeta_reduce", [("zeta_reduce(e)", "rewrites every multiple zeta value in e (expression or series) in the Data Mine basis."),
                          ("zeta_reduce(e, even_basis=\"zeta\")", "writes ζ(2) instead of π²/6."),
                          ("zeta_reduce(e, regularization=\"stuffle\" | \"shuffle\", T=t)", "also reduces divergent words (s1 = 1) with ζ(1) = T (T = EulerGamma for stuffle, the η convention; 0 for shuffle).")],
          details=["MZVs up to the weight cap (zeta_max_weight(), 20 by default); Euler sums (alternating) up to weight 8. A polynomial in MZVs is reduced monomial by monomial over a shared prefix tree, without a global expansion. If an alternating sum occurs, every value in e uses the basis of Euler sums (which contains the MZV basis and log 2).",
                   "Every relation used is a theorem, and each reduction is verified exactly over Q: the result is proved. Completeness (that the basis elements are independent) rests on the dimension conjecture; the basis size is checked against Zagier's (MZV) and Broadhurst–Deligne's (Euler sums) dimensions at each weight.",
                   "Weights ≥ 10 are cached on disk (`~/.cache/wolfsymb`, or `$WOLFSYMB_CACHE_DIR`; `WOLFSYMB_NO_CACHE=1` disables)."],
          examples={"Basic examples": ["zeta_reduce(zeta(3, 1))", "zeta_reduce(zeta(4, 2))", "zeta_reduce(zeta(3, 5))"],
                    "Options": ["zeta_reduce(zeta(2, 2), even_basis='zeta')"],
                    "Scope": ["zeta_reduce(zeta(3)*zeta(5) - zeta(5, 3) - zeta(3, 5))", "zeta_reduce(zeta(-2, 1) + mzv(-1)**2)",
                              "zeta_reduce(series(eta(symbol('u'), 3, 2), symbol('u'), 0, 1))"],
                    "Regularization": ["zeta_reduce(zeta(1, 2), regularization='stuffle')", "zeta_reduce(zeta(1, 1), regularization='shuffle', T=symbol('T'))"],
                    "Possible issues": ["# raises E_ETA_DIVERGENT: divergent words need a regularization\nzeta_reduce(zeta(1, 2))"]},
          algorithms=REDUCE_CREDITS,
          related=["zeta_basis", "zeta", "mzv", "relations.prove_relation"], guides=["eta-zeta"]),

    entry("zeta_basis", [("zeta_basis(w)", "the irreducible MZVs of weight ≤ w used by zeta_reduce, as index tuples."),
                         ("zeta_basis(w, alternating=True)", "the generators of the Euler sums of weight ≤ w.")],
          examples={"Basic examples": ["zeta_basis(13)", "zeta_basis(6, alternating=True)"]},
          algorithms=REDUCE_CREDITS,
          related=["zeta_reduce"], guides=["eta-zeta"]),

    entry("eta.zeta_reduce_check", module="wolfsymb.eta", setup="from wolfsymb.eta import *\n", usage=[("eta.zeta_reduce_check(words, digits=30)", "the largest |ζ(w) − reduction(w)| over the words, both evaluated with Arb: an exactness check.")],
          examples={"Basic examples": ["zeta_reduce_check([(5, 3), (3, 3, 2)])"],
                    "Options": ["zeta_reduce_check([(7, 3)], digits=60)"]},
          related=["zeta_reduce"], guides=["eta-zeta"]),

    entry("eta.zeta_stats", module="wolfsymb.eta", setup="from wolfsymb.eta import *\n", usage=[("eta.zeta_stats()", "the counters of the MZV/η layer: words reduced, table loads (lazy), builds and their seconds, refusals by code, η requests, self-checks, the weight cap and the build policy."),
                             ("eta.zeta_stats_reset()", "clears the counters.")],
          details=["Nothing falls back silently to another backend: a refusal is an error with a code (E_ETA_WEIGHT, E_ETA_TABLES, E_ETA_DIVERGENT, E_ETA_POLE, E_ETA_DEPTH) and is counted here."],
          examples={"Basic examples": ["sorted(zeta_stats())[:4]"]},
          related=["eta.zeta_max_weight", "eta.set_zeta_table_builds"], guides=["eta-zeta"]),

    entry("eta.zeta_max_weight", module="wolfsymb.eta", setup="from wolfsymb.eta import *\n", usage=[("eta.zeta_max_weight()", "the MZV weight cap (20 by default, $WOLFSYMB_MAX_ZETA_WEIGHT); the C++ kernel is its only source.")],
          examples={"Basic examples": ["zeta_max_weight()"]},
          related=["eta.set_zeta_max_weight", "zeta_reduce"], guides=["eta-zeta"]),

    entry("eta.set_zeta_max_weight", module="wolfsymb.eta", setup="from wolfsymb.eta import *\n", usage=[("eta.set_zeta_max_weight(w)", "raises or lowers the weight cap (2 ≤ w ≤ 30). Weights above the cached tables need a build: `wolfsymb zeta-tables build w`.")],
          details=["Table sizes grow about 2.8× per weight: weight 18 is 100 MB of text, 19 about 280 MB and 20 about 780 MB (about 5× smaller with zstd). Tables are loaded lazily and memory-mapped."],
          examples={"Basic examples": ["set_zeta_max_weight(20)\nzeta_max_weight()"]},
          related=["eta.zeta_max_weight", "eta.zeta_tables_cached"], guides=["eta-zeta"]),

    entry("eta.set_zeta_table_builds", module="wolfsymb.eta", setup="from wolfsymb.eta import *\n", usage=[("eta.set_zeta_table_builds(False)", "a reduction that needs a table that is neither loaded nor on disk raises E_ETA_TABLES at once instead of starting a build (minutes to hours from weight 17).")],
          examples={"Basic examples": ["set_zeta_table_builds(True)"]},
          related=["eta.zeta_tables_cached", "eta.set_zeta_max_weight"], guides=["eta-zeta"]),

    entry("eta.zeta_tables_cached", module="wolfsymb.eta", setup="from wolfsymb.eta import *\n", usage=[("eta.zeta_tables_cached(w)", "whether every reduction table up to weight w is loaded or on disk, so no build is needed.")],
          examples={"Basic examples": ["zeta_tables_cached(9)"]},
          related=["eta.set_zeta_table_builds"], guides=["eta-zeta"]),

    entry("mzv_motivic.zeta_sv", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("zeta_sv(s1, ..., sk)", "the single-valued MZV zetaSV(s1, …, sk) = sv(ζ(s1, …, sk)) as an expression.")],
          details=["Brown's single-valued map sv is a ring homomorphism with sv(ζ(2)) = 0 and sv(ζ(2n+1)) = 2ζ(2n+1); in the f-alphabet sv(w) = Σ_{uv=w} u ш ṽ, f2 ↦ 0.",
                   "Index order: s1 on the largest summation index; Brown writes the reverse (his ζ_sv(3,5) is zeta_sv(5, 3)). Mathematica: `ZetaSV[s1, ...]`."],
          examples={"Basic examples": ["zeta_sv(5, 3)", "zeta_sv_expand(zeta_sv(3, 5, 3))"]},
          algorithms=SV_CREDITS,
          related=["mzv_motivic.zeta_sv_expand", "mzv_motivic.to_zeta_sv", "mzv_motivic.zeta_sv_numeric"], guides=["eta-zeta"]),

    entry("mzv_motivic.zeta_sv_expand", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("zeta_sv_expand(e)", "every zetaSV(...) in e written in ordinary MZVs (Data Mine basis), expanded."),
                 ("zeta_sv_expand(e, even_basis=\"zeta\")", "writes ζ(2) instead of π²/6 where it occurs.")],
          examples={"Basic examples": ["zeta_sv_expand(zeta_sv(5, 3))", "zeta_sv_expand(zeta_sv(3) * zeta_sv(5) - zeta_sv(4))"],
                    "Options": ["zeta_sv_expand(zeta_sv(3, 3), even_basis='zeta')"]},
          algorithms=SV_CREDITS,
          related=["mzv_motivic.to_zeta_sv", "zeta_reduce"], guides=["eta-zeta"]),

    entry("mzv_motivic.to_zeta_sv", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("to_zeta_sv(e)", "e (a polynomial in MZVs, weight-0 symbols as coefficients) in the single-valued basis: products of zetaSV(g), g the odd-weight Data Mine generators.")],
          details=["An exact linear solve weight by weight; an expression outside the single-valued algebra (π², ζ(5,3) alone, …) raises E_NOT_SINGLE_VALUED."],
          examples={"Basic examples": ["to_zeta_sv(4 * zeta(3)**2 + 6 * zeta(7))", "to_zeta_sv(zeta_sv_expand(zeta_sv(3, 5, 3)))"],
                    "Scope": ["to_zeta_sv(symbol('x') * zeta(3))"],
                    "Possible issues": ["# raises E_NOT_SINGLE_VALUED\nto_zeta_sv(zeta(5, 3))"]},
          related=["mzv_motivic.is_single_valued", "mzv_motivic.zeta_sv_expand"], guides=["eta-zeta"]),

    entry("mzv_motivic.zeta_sv_numeric", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("zeta_sv_numeric(e, digits=30)", "the value of e (zetaSV and MZVs), a certified Arb ball.")],
          examples={"Basic examples": ["zeta_sv_numeric(zeta_sv(5, 3))", "zeta_sv_numeric(zeta_sv(3, 5, 3), digits=50)"]},
          related=["mzv_motivic.zeta_sv_expand"], guides=["eta-zeta"]),

    entry("mzv_motivic.is_single_valued", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("is_single_valued(e)", "whether e lies in the algebra of single-valued MZVs.")],
          examples={"Basic examples": ["is_single_valued(zeta(3)**2)", "is_single_valued(zeta(5, 3))"]},
          related=["mzv_motivic.to_zeta_sv"], guides=["eta-zeta"]),

    entry("mzv_motivic.zeta_sv_generators", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("zeta_sv_generators(w)", "the odd-weight Data Mine generators of weight ≤ w; zetaSV of them, and their products, span the single-valued MZVs.")],
          examples={"Basic examples": ["zeta_sv_generators(13)"]},
          related=["mzv_motivic.to_zeta_sv", "zeta_basis"], guides=["eta-zeta"]),

    entry("mzv_motivic.zeta_derivative", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("zeta_derivative(e, r)", "Brown's derivation ∂_r (r odd ≥ 3), \"the derivative with respect to ζ(r)\": an MZV expression of weight (weight − r).")],
          details=["∂_r(e) is the ζ(r) component of the infinitesimal coaction D_r(e); in the f-alphabet it strips a leading f_r. It is a derivation, kills ζ(2) and satisfies ∂_r ζ(r) = 1.",
                   "Canonical for r ≤ 9; from r = 11 on it depends on the basis of the Lie coalgebra L_r (here the Data Mine generators)."],
          examples={"Basic examples": ["zeta_derivative(zeta(5, 3), 5)", "zeta_derivative(zeta(3) * zeta(5), 3)", "zeta_derivative(zeta(3, 5, 3), 3)"]},
          algorithms=MOT_CREDITS,
          related=["mzv_motivic.zeta_coaction", "mzv_motivic.zeta_f_alphabet"], guides=["eta-zeta"]),

    entry("mzv_motivic.zeta_coaction", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("zeta_coaction(e, r)", "the infinitesimal motivic coaction D_r(e), r odd ≥ 3, as [(h, X_h)]: D_r(e) = Σ h ⊗ X_h over the weight-r Data Mine generators h.")],
          details=["D_r I(a0; a1…aN; aN+1) = Σ_p I^L(a_p; a_{p+1}…a_{p+r}; a_{p+r+1}) ⊗ I(a0; a1…a_p, a_{p+r+1}…aN; aN+1) on iterated integrals (shuffle-regularised), extended to products by the Leibniz rule; the left factor is read modulo products and ζ(2).",
                   "Mathematica: `WolfSymbZetaCoaction[e, r]` gives Σ CircleTimes[h, X_h]."],
          examples={"Basic examples": ["zeta_coaction(zeta(3) * zeta(5), 3)", "zeta_coaction(zeta(3, 5, 3), 3)"]},
          algorithms=MOT_CREDITS,
          related=["mzv_motivic.zeta_derivative"], guides=["eta-zeta"]),

    entry("mzv_motivic.zeta_f_alphabet", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("zeta_f_alphabet(e)", "Brown's f-alphabet image φ(e) = Σ c f2^k fWord(a1, …, an).")],
          details=["φ(ζ(2n+1)) = fWord(2n+1), φ(ζ(2)) = f2, φ(ξ) = Σ_r f_r φ(∂_r ξ), multiplicative on the Data Mine generators (products of words are shuffles); the pure f2 term of even-weight generators is chosen 0.",
                   "Mathematica: `FWord[a1, ...]` and `FTwo` (f2)."],
          examples={"Basic examples": ["zeta_f_alphabet(zeta(5, 3))", "zeta_f_alphabet(zeta(3, 5, 3))"]},
          algorithms=MOT_CREDITS,
          related=["mzv_motivic.from_f_alphabet", "mzv_motivic.zeta_derivative"], guides=["eta-zeta"]),

    entry("mzv_motivic.from_f_alphabet", module="wolfsymb.mzv_motivic", setup=MOTSETUP,
          usage=[("from_f_alphabet(f)", "an expression in f2 and fWord(...) back to MZVs (the inverse of zeta_f_alphabet).")],
          examples={"Basic examples": ["from_f_alphabet(zeta_f_alphabet(zeta(3, 5, 3)))", "from_f_alphabet(-5 * function('fWord', 2)(5, 3))"]},
          related=["mzv_motivic.zeta_f_alphabet"], guides=["eta-zeta"]),

    entry("hpl", [("hpl(x, m1, ..., mk)", "the harmonic polylogarithm H(m₁,…,m_k; x) as an expression (letters −1, 0, 1).")],
          details=["L0 rules: empty word → 1; all-zero words → logᵏ x/k!; H(w; 0) = 0; H(−1; x) = log(1+x), H(1; x) = −log(1−x); at x = ±1 MZVs and Euler sums.",
                   "Derivative: d/dx H(m, w; x) = f_m(x) H(w; x), f₀ = 1/x, f₁ = 1/(1−x), f₋₁ = 1/(1+x).",
                   "Mathematica syntax: `HPL[{m1, ..., mk}, x]` (Maître's package)."],
          definition=r"$H(a_1,\ldots,a_n;x) = \int_0^x f_{a_1}(t)\,H(a_2,\ldots,a_n;t)\,dt$, $f_0(t) = 1/t$, $f_1(t) = 1/(1-t)$, $f_{-1}(t) = 1/(1+t)$.",
          setup="x = symbol('x')\n",
          examples={"Basic examples": ["hpl(x, 0, 1)", "diff(hpl(x, 1, 0, 1), x)", "hpl(1, 0, 1)",
                                       "evaluate(hpl(Fraction(1, 3), 0, 1), backend='arb', digits=20)"],
                    "Scope": ["to_mathematica(hpl(x, -1, 0, 1))", "hpl(x, 0, 0)"]},
          algorithms=POLYLOG_CREDITS,
          related=["mpl", "polylog.hpl", "zeta"], guides=["eta-zeta"]),

    entry("mpl", [("mpl(y, a1, ..., an)", "Goncharov's multiple polylogarithm G(a₁,…,a_n; y) as an expression.")],
          details=["Letters in {0, ±1} turn into HPLs (H(1; x) = −G(1; x): every letter +1 gives a sign).",
                   "The derivative is the full total differential (letters may be symbolic). Mathematica syntax: `G[{a1, ..., an}, y]`."],
          definition=r"$G(a_1,\ldots,a_n;y) = \int_0^y \frac{dt}{t - a_1}\,G(a_2,\ldots,a_n;t)$, $G(;y) = 1$.",
          setup="y = symbol('y')\n",
          examples={"Basic examples": ["mpl(y, 1)", "mpl(y, 2, 3)", "evaluate(mpl(Fraction(1, 2), 2, 3), backend='arb', digits=20)"]},
          algorithms=POLYLOG_CREDITS,
          related=["hpl", "polylog.G"], guides=["eta-zeta"]),
]

# Numerical polylog functions (wolfsymb.polylog).
PL = "from wolfsymb import polylog\n"
ENTRIES += [
    entry("polylog.mzv", [("polylog.mzv(s1, ..., sk, digits=30)", "the multiple zeta value (or Euler sum, negative indices) as a certified ball."),
                          ("polylog.mzv(*s, digits=d, output=\"mpmath\", method=\"holder\"|\"akhilesh\"|\"auto\")", "chooses the output type and the evaluator.")],
          module="wolfsymb.polylog",
          details=["Two evaluators with proved tail bounds: Hölder convolution at p = 2 (all words, converges like 2⁻ⁿ) and Akhilesh's double tails (positive words, 4⁻ⁿ); `method=\"auto\"` picks by predicted cost.",
                   "Values are cached per word and precision."],
          definition=MZV_DEF, setup=PL,
          examples={"Basic examples": ["polylog.mzv(2, 1, digits=30)", "polylog.mzv(3, 5, 3, digits=60)"],
                    "Options": ["polylog.mzv(5, 3, digits=40, output='mpmath')", "polylog.mzv_method([(3, 5, 3)], digits=1000)"],
                    "Scope": ["polylog.mzv(-1, digits=25)", "polylog.mzv(2, -1, digits=25)"]},
          algorithms=POLYLOG_CREDITS, related=["polylog.mzv_batch", "polylog.euler_sum", "zeta", "polylog.mzv_method"], guides=["eta-zeta"]),
    entry("polylog.euler_sum", [("polylog.euler_sum(s1, ..., sk, signs=(σ1, ..., σk), digits=30)", "the alternating sum ζ(s; σ), from separate signs or signed indices.")],
          module="wolfsymb.polylog", definition=MZV_DEF, setup=PL,
          examples={"Basic examples": ["polylog.euler_sum(2, 1, signs=(-1, 1), digits=25)", "polylog.euler_sum(-2, 1, digits=25)"]},
          algorithms=POLYLOG_CREDITS, related=["polylog.mzv", "mzv"], guides=["eta-zeta"]),
    entry("polylog.mzv_batch", [("polylog.mzv_batch(words, digits=30)", "many MZVs / Euler sums at once; words sharing suffixes share their sums.")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.mzv_batch([(2, 1), (3,), (2, 2)], digits=20)"]},
          algorithms=POLYLOG_CREDITS, related=["polylog.mzv"], guides=["eta-zeta"]),
    entry("polylog.mzv_method", [("polylog.mzv_method(words, digits=30)", "the evaluator `method=\"auto\"` chooses for a batch, with both predicted costs.")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.mzv_method([(5, 3)], digits=100)", "polylog.mzv_method([(5, 3)], digits=5000)"]},
          related=["polylog.mzv"], guides=["eta-zeta"]),
    entry("polylog.hpl", [("polylog.hpl(word, x, digits=30)", "H(word; x) for x anywhere in the complex plane, as a certified ball."),
                          ("polylog.hpl(word, x, side=-1)", "takes x − i0 on the branch cuts (default x + i0, as Maître's HPL).")],
          module="wolfsymb.polylog",
          details=["Values of all suffixes are transported along a path from 0 by Taylor steps of ratio ≤ 1/2; x = ±1 goes through the MZV engine.",
                   "Divergent endpoint values (e.g. H(1; 1)) raise instead of returning a number."],
          setup=PL,
          examples={"Basic examples": ["polylog.hpl([0, 1], Fraction(1, 2), digits=25)", "polylog.hpl([1, 0, -1], 3, digits=20)"],
                    "Options": ["polylog.hpl([1], 3, digits=15, side=-1)"],
                    "Possible issues": ["# raises: H(1; 1) diverges\npolylog.hpl([1], 1)"]},
          algorithms=POLYLOG_CREDITS, related=["hpl", "polylog.hpl_batch", "polylog.G"], guides=["eta-zeta"]),
    entry("polylog.hpl_batch", [("polylog.hpl_batch(words, x, digits=30)", "many HPLs at one argument (shared suffixes evaluated once).")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.hpl_batch([[0, 1], [1, 1], [0, 0, 1]], Fraction(1, 3), digits=15)"]},
          algorithms=POLYLOG_CREDITS, related=["polylog.hpl"], guides=["eta-zeta"]),
    entry("polylog.G", [("polylog.G(a, y, digits=30)", "Goncharov's G(a₁,…,a_n; y) for complex letters and argument, as a certified ball.")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.G([2, 3], Fraction(1, 2), digits=20)", "polylog.G([1, 0], 2, digits=15)"]},
          algorithms=POLYLOG_CREDITS, related=["mpl", "polylog.G_batch", "polylog.hpl"], guides=["eta-zeta"]),
    entry("polylog.G_batch", [("polylog.G_batch(words, y, digits=30)", "many G functions at one argument.")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.G_batch([[2], [2, 3]], Fraction(1, 2), digits=15)"]},
          algorithms=POLYLOG_CREDITS, related=["polylog.G"], guides=["eta-zeta"]),
    entry("polylog.mzv_dual", [("polylog.mzv_dual(s)", "the dual word: ζ(s) = ζ(dual s) (positive indices).")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.mzv_dual((3, 1))", "polylog.mzv_dual((2, 1))"]},
          related=["polylog.mzv_letters", "zeta_reduce"], guides=["eta-zeta"]),
    entry("polylog.mzv_letters", [("polylog.mzv_letters(s)", "the G-word of an MZV / Euler sum: ζ(s) = (−1)ᵏ G(a; 1), letters 0, ±1.")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.mzv_letters((3, 1))", "polylog.mzv_letters((2, -1))"]},
          related=["polylog.mzv_dual", "polylog.shuffle"], guides=["eta-zeta"]),
    entry("polylog.stuffle", [("polylog.stuffle(a, b)", "the quasi-shuffle product of two signed words.")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.stuffle((2,), (3,))"]},
          related=["eta.stuffle", "polylog.shuffle"], guides=["eta-zeta"]),
    entry("polylog.shuffle", [("polylog.shuffle(a, b)", "the shuffle product of two letter words (G(a) G(b) = Σ n G(w)).")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.shuffle((0, 1), (1,))"]},
          related=["polylog.stuffle", "polylog.mzv_letters"], guides=["eta-zeta"]),
    entry("polylog.clear_cache", [("polylog.clear_cache()", "forgets the cached MZV values.")],
          module="wolfsymb.polylog", setup=PL,
          examples={"Basic examples": ["polylog.clear_cache()"]},
          related=["polylog.mzv"], guides=["eta-zeta"]),
]

REL = "from wolfsymb.relations import find_integer_relation, check_relation, prove_relation, identify\n"
REL_CREDITS = """
- PSLQ: H. R. P. Ferguson, D. H. Bailey, S. Arno, Math. Comp. 68 (1999); D. H. Bailey, J. M. Borwein,
  *PSLQ: an algorithm to discover integer relations* (2009). Implementation: mpmath.
- LLL: A. K. Lenstra, H. W. Lenstra, L. Lovász, Math. Ann. 261 (1982); implementation: FLINT `fmpz_lll`.
- Trust levels follow the WolfSymb MZV/LLL/HPL algorithms survey (2026): a candidate is never a proof;
  a ball excluding zero is a disproof.
"""
ENTRIES += [
    entry("relations.find_integer_relation",
          [("find_integer_relation(values, digits=100, max_coeff=10**12)", "a candidate integer relation Σ aᵢxᵢ = 0 among numerical constants (LLL)."),
           ("find_integer_relation(values, method=\"pslq\", gaussian=True)", "uses PSLQ (real values), or allows coefficients in ℤ[i].")],
          module="wolfsymb.relations",
          details=["Statuses: \"candidate\" (consistent with zero when re-checked at about 1.5× the precision; not a proof), \"not_found\", \"insufficient_precision\" (precision below n × digits of max_coeff).",
                   "A `Relation` has no truth value, to keep candidates from being used as facts."],
          setup=REL,
          examples={"Basic examples": ["find_integer_relation([zeta(2, 1), zeta(3)], digits=50)"],
                    "Options": ["find_integer_relation([zeta(2, 1), zeta(3)], digits=50, method='pslq')",
                                "find_integer_relation([parse('eta(I, 3, 2)'), zeta(3, 2)], digits=40, gaussian=True)"],
                    "Possible issues": ["find_integer_relation([zeta(w) for w in range(2, 14)], digits=20).status"]},
          algorithms=REL_CREDITS, related=["relations.prove_relation", "relations.check_relation", "relations.identify"], guides=["eta-zeta"]),
    entry("relations.check_relation", [("check_relation(values, coefficients, digits=100)", "\"rejected\" if the ball of Σ aᵢxᵢ excludes zero (a proof the relation is false), else \"consistent\".")],
          module="wolfsymb.relations", setup=REL,
          examples={"Basic examples": ["check_relation([zeta(2, 1), zeta(3)], [1, -2])", "check_relation([zeta(2, 1), zeta(3)], [1, -1])"]},
          algorithms=REL_CREDITS, related=["relations.find_integer_relation", "relations.prove_relation"], guides=["eta-zeta"]),
    entry("relations.prove_relation", [("prove_relation(values, coefficients)", "tries to prove Σ aᵢxᵢ = 0 exactly (zeta_reduce, then exact expansion): \"proved\" or \"unproved\".")],
          module="wolfsymb.relations",
          details=["\"unproved\" is not a disproof; the exact remainder is returned in `.residual`."],
          setup=REL,
          examples={"Basic examples": ["prove_relation([zeta(2, 1), zeta(3)], [1, -1])", "prove_relation([pi, E], [1, -1]).status"]},
          algorithms=REDUCE_CREDITS, related=["zeta_reduce", "relations.find_integer_relation"], guides=["eta-zeta"]),
    entry("relations.identify", [("identify(x, basis, digits=100)", "x as a rational combination of the basis: (expression, relation, proof).")],
          module="wolfsymb.relations", setup=REL,
          examples={"Basic examples": ["identify(zeta(4, 2), [zeta(3)**2, pi**6], digits=60)[0]",
                                       "identify(mzv(-2, 1), [zeta(3)], digits=40)[2].status"],
                    "Possible issues": ["# zeta(5, 3) is irreducible: no relation is found with zeta(3) zeta(5) and pi^8",
                                        "identify(zeta(5, 3), [zeta(3)*zeta(5), pi**8], digits=80)[1].status"]},
          algorithms=REL_CREDITS, related=["relations.find_integer_relation", "relations.prove_relation", "zeta_reduce"], guides=["eta-zeta"]),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'zeta': 'zeta(2)\nzeta(0)\nN(zeta(3), 12)',
    'hpl': 'hpl(x, 0, 1)\nN(hpl(1/2, 0, 1), 10)',
    'mpl': 'mpl(y, 1)\nN(mpl(1/2, 0, 1), 10)',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'EtaAlgebra': ["E1 = EtaAlgebra(u, convention='C1')\nE1.conventions['sigma']", "EtaAlgebra(u, step=I).conventions['sigma']"],
    'EtaAlgebra.check_numeric': ['F = EtaAlgebra(u)\nF.check_numeric(eta(u, 2), eta(u, 2) + 1, points=2, digits=20, seed=7)', 'F.check_numeric(eta(u, 2) * eta(u, 3) - F.canonical(eta(u, 2) * eta(u, 3)), rhs=0, points=2)'],
    'polylog.G': ["polylog.G([0, 1], Fraction(1, 2), digits=15, output='complex')", 'polylog.G([0, 1], 2, digits=15, side=-1)'],
    'polylog.G_batch': ["polylog.G_batch([[0, 1], [1, 0]], Fraction(1, 2), digits=15, output='complex')", 'polylog.G_batch([[0, 1]], 2, digits=15, side=-1)'],
    'polylog.euler_sum': ["polylog.euler_sum(2, 1, digits=15, output='complex')"],
    'polylog.hpl': ["polylog.hpl([0, 1], Fraction(1, 2), digits=15, output='complex')", 'polylog.hpl([0, 1], 2, digits=15, side=-1)'],
    'polylog.hpl_batch': ["polylog.hpl_batch([[0, 1], [1, 0]], Fraction(1, 2), digits=15, output='complex')", 'polylog.hpl_batch([[0, 1]], 2, digits=15, side=-1)'],
    'polylog.mzv': ["polylog.mzv(3, 2, digits=20, method='holder')", "polylog.mzv(3, 2, digits=20, method='akhilesh')"],
    'polylog.mzv_batch': ["polylog.mzv_batch([(2,), (3, 2)], digits=20, method='holder', output='complex')"],
    'relations.check_relation': ['check_relation([zeta(2, 1), zeta(3)], [1, -1], digits=40)'],
    'relations.find_integer_relation': ['find_integer_relation([zeta(2, 1), zeta(3)], digits=40, max_coeff=100)'],
    'relations.identify': ["identify(pi**2/6, [zeta(2)], digits=40, max_coeff=100, method='lll')", "identify(pi**2/6, [zeta(2)], digits=40, method='pslq')"],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])

# Details for records whose usage line is the whole story otherwise (documentation audit 2026-10-26).
DETAILS = {
    "EtaAlgebra.product": ["Words in the same shift class (shifts differing by a multiple of i) are multiplied by the "
                           "quasi-shuffle (stuffle) product; words from different classes stay as a product.",
                           "The result is in the canonical form of `E.canonical`, so equal products print identically."],
    "EtaAlgebra.diff": ["Differentiates term by term: rational coefficients by the ordinary rule, each η-word by raising one index "
                        "at a time (d/du η_s(u) = −s η_{s+1}(u) for depth 1), so the result stays in the algebra.",
                        "The result is canonical (`E.canonical`)."],
    "EtaAlgebra.terms": ["The data view of the canonical form: each term is (coefficient, [(shift, word), …]) with the "
                         "word as a tuple of signed indices; the empty list stands for the rational part.",
                         "Use it to iterate over a large result instead of printing it."],
    "EtaAlgebra.summary": ["A cheap size report of the canonical form (a dict): number of terms, distinct words, the "
                           "largest weight and depth, and the shift classes that occur.",
                           "Nothing is expanded beyond the canonical form."],
    "zeta_basis": ["The basis is the one zeta_reduce reduces to (the Data Mine basis, weights up to 18 for MZVs); an "
                   "index tuple (s1, …, sk) stands for ζ(s1, …, sk), a negative index for an alternating slot.",
                   "Of the single zeta values only ζ(2) appears: ζ(2k) is a rational multiple of ζ(2)^k."],
    "polylog.euler_sum": ["Two equivalent inputs: signed indices (−2 means index 2 with sign −1), or positive indices "
                          "with `signs=(±1, …)`, one sign per index.",
                          "The value is a certified ball (`output='ball'`, default); divergent words (s1 = 1 with sign +1) raise."],
    "polylog.mzv_batch": ["Words are tuples of indices (negative = alternating). Words sharing suffixes share their "
                          "nested sums, so a batch is cheaper than separate calls.",
                          "`method='auto'` picks Hölder convolution or Akhilesh's double tails by predicted cost "
                          "(`polylog.mzv_method` shows the choice)."],
    "polylog.mzv_method": ["Returns a dict with the chosen method ('holder' or 'akhilesh') and both predicted costs; "
                           "nothing is evaluated.",
                           "Akhilesh's double tails win at high precision, Hölder convolution at low precision and depth."],
    "polylog.hpl_batch": ["The words are lists of letters −1, 0, 1 (Maître's notation); all values at one argument x "
                          "share the path continuation and their common suffixes.",
                          "`side` selects x + i0 (+1, default) or x − i0 (−1) on the cuts, as in `polylog.hpl`."],
    "polylog.G": ["Letters and the argument are exact complex numbers (integers, Fractions, Gaussian rationals or "
                  "exact expressions); trailing-zero words are regularised as usual (G(0,…,0; y) = logⁿ y / n!).",
                  "Values come from Taylor path continuation with certified error bounds; on a cut `side` chooses "
                  "y + i0 (+1, default) or y − i0 (−1).",
                  "`mpl(y, a1, …)` is the expression head of the same function."],
    "polylog.G_batch": ["The words are lists of letters, all at the same argument y; letters are identified by exact "
                        "value, so common letters and suffixes are evaluated once.",
                        "Options as in `polylog.G` (`digits`, `side`, `output`)."],
    "polylog.mzv_dual": ["Duality ζ(s) = ζ(dual s) holds for positive indices with s1 ≥ 2: the 0/1 word of s is "
                         "reversed and 0 ↔ 1 exchanged.",
                         "Useful for checks and for choosing the cheaper of the two words."],
    "polylog.mzv_letters": ["The iterated-integral form: ζ(s1, …, sk) = (−1)ᵏ G(a; 1) with letters 0 and ±1 "
                            "(signs of alternating indices become letters −1).",
                            "Pair it with `polylog.shuffle` to multiply MZVs as iterated integrals."],
    "polylog.stuffle": ["Returns {word: multiplicity}: ζ(a) ζ(b) = Σ n ζ(w). Merged letters add their indices and "
                        "multiply their signs (signed words as in `mzv`).",
                        "The same product as the η-word product of `eta.stuffle`."],
    "polylog.shuffle": ["Returns {word: multiplicity}: G(a; y) G(b; y) = Σ n G(w; y) over the shuffles of the two "
                        "letter words.",
                        "Together with `polylog.stuffle` it gives the double-shuffle relations between MZVs."],
    "polylog.clear_cache": ["The MZV evaluators cache values by word and precision; the cache is shared by the "
                            "process and lives until this call (or exit).",
                            "Only needed to bound memory in long runs, or to time cold evaluations."],
    "relations.check_relation": ["The values are evaluated as balls at `digits` digits; \"rejected\" means the ball "
                                 "of Σ aᵢxᵢ excludes 0, which proves the relation false.",
                                 "\"consistent\" is not a proof: use `prove_relation` for an exact proof."],
    "relations.identify": ["Finds an integer relation between x and the basis (LLL by default, `method='pslq'` "
                           "for PSLQ) and solves it for x; returns (expression, Relation, Proof).",
                           "The expression is a numerical candidate unless `Proof.status == 'proved'` (the "
                           "relation was proved exactly by `prove_relation`, e.g. by zeta_reduce).",
                           "`integrate` uses the same machinery for definite integrals it identifies numerically "
                           "(message W_IDENTIFIED)."],
}
for _e in ENTRIES:
    if _e.name in DETAILS and not _e.details:
        _e.details = DETAILS[_e.name]

# Hypergeometric functions in WolfSymb

WolfSymb treats a hypergeometric function as a branch-aware, parameter-dependent solution of a holonomic system
that has many representations: a series, a transformed series, an ODE germ transported along a path, an expansion
at a singular point, a contiguity relation to a better-conditioned anchor, a Mellin–Barnes integral. The engine
picks a representation for each request, says which one and why (`plan.explain()`), and labels every number with
what is known about it. This guide shows what the engine does and how to use it; the reference pages
(`help("hyper_eval")`, the guides `hypergeometric`, `hypergeometric-symbolic`, `hypergeometric-continuation`,
`hypergeometric-multivariate`, `hypergeometric-visual`) list every function and option.

All examples below run as shown (Python, `from wolfsymb import *`, `from fractions import Fraction as R`,
`a, b, c, z, x, y, e = symbols("a b c z x y e")`); outputs are abridged.

## 1. The heads

| WolfSymb | Mathematica | |
|---|---|---|
| `hypergeometric0F1(b, z)`, `hypergeometric1F1(a, b, z)`, `hypergeometric2F1(a, b, c, z)` | `Hypergeometric0F1` … | Kummer M, Gauss F |
| `hypergeometricU(a, b, z)` | `HypergeometricU` | Tricomi U |
| `hypergeometricPFQ([a..], [b..], z)` | `HypergeometricPFQ[{a..}, {b..}, z]` | generalized pFq |
| `...Regularized` forms | `...Regularized` | divided by ∏Γ(b_j), entire in the parameters |
| `appellF1(a, b1, b2, c, x, y)` … `appellF4(a, b, c1, c2, x, y)` | `AppellF1` … `AppellF4` | Appell's double series |
| `hypergeometricPFQDerivative` (built by `diff`) | `Derivative[{m..}, {n..}, 0][HypergeometricPFQ]` | parameter derivatives |

`hyper(a_list, b_list, z, regularized=False)` builds the right head (2F1 for two upper and one lower parameter,
the variadic pFq otherwise). Argument order and principal values are Mathematica's; the heads print and parse as
Mathematica, LaTeX (`{}_2F_1(a, b; c; z)`, `F_1(a; b_1, b_2; c; x, y)`), FacetIR, CBOR and in scripts.

```python
hyper([a, b], [c], z)                     # hypergeometric2F1(a, b, c, z)
diff(hypergeometric2F1(a, b, c, z), z)    # a * b * hypergeometric2F1(a + 1, b + 1, c + 1, z) / c
diff(appellF1(a, b, c, R(5, 4), x, y), x) # 4 * a * b * appellF1(a + 1, b + 1, c, 9/4, x, y) / 5
evaluate(hypergeometric2F1(R(1, 3), R(1, 2), R(1, 5), 3), backend="arb", digits=30)
# -0.732757968130532859488002091513 + -0.675166690322385102319061462218*I
```

## 2. Principal values and germs

A plain call is the **principal value**: the cut of q+1Fq is z ∈ (1, ∞), approached from below (Im z < 0), as
Mathematica and DLMF; U's cut is (−∞, 0]. `evaluate(..., backend="arb")` returns a certified ball or raises; it
never returns an unenclosed number.

Everything off the principal sheet is a **germ**: a local basis with certified initial data and the path that
produced it. Two germs at the same point are equal only if their paths are in the same class:

```python
g = hyper_germ(hypergeometric2F1(1, 1, 2, z), at=R(1, 2))     # -log(1 - z)/z
up = hyper_continue(g, [R(1, 2), 1 + I, 2])                  # value  +i pi/2, sheet "z = 2, g[1]^-1"
dn = hyper_continue(g, [R(1, 2), 1 - I, 2])                  # value  -i pi/2, sheet "z = 2, trivial word (principal)"
hyper_monodromy(hypergeometric2F1(1, 1, 2, z), around=1).matrix   # 2x2 ball matrix (entries 1 - 2 pi i, ..., 4 pi i)
```

The transport is certified Taylor stepping of the hypergeometric ODE with majorant tail bounds (NumGfun design,
`cpp/holonomic`): connection matrices between local Frobenius bases (logarithms included) and monodromy around 0, 1
and ∞ come out as ball matrices. `ContinuationPath` holds exact polygons, loops (`ContinuationPath.loop`) and
their homotopy words.

## 3. Parameters: the regularized family and poles

The ordinary function has poles where a lower parameter is a non-positive integer; the regularized function is
finite there. The engine never silently replaces one by the other:

```python
hyper_poles(hypergeometric2F1(a, b, c, z), c)        # PoleFamily(c = 0, -1, -2, ..., order 1)
evaluate(hypergeometric2F1(1, 1, 0, R(1, 2)), backend="arb")              # raises ParameterPole
evaluate(hypergeometric2F1Regularized(1, 1, 0, R(1, 2)), backend="arb")   # 2.0000000000000000000
hyper_parameter_limit(hypergeometric2F1Regularized(a, b, c, z), {c: 0})
# ParameterLimit(Regular: a * b * z * hypergeometric2F1Regularized(a + 1, b + 1, 2, z))
```

`hyper_laurent(F, c, around, order)` gives parameter Laurent jets; resonant connection formulas (c − a − b ∈ ℤ at
z = 1, a − b ∈ ℤ at ∞) are expanded as a whole combination, so the separate poles of the connection coefficients
cancel before anything is evaluated (`hyper_parameter_limit(..., at=1)`).

## 4. Shifts, contiguity and certificates

Integer parameter shifts reduce to the jet basis [F, θF] (θ = z d/dz) with exact rational coefficients, along a
lattice path that avoids the singular divisors; each reduction carries a certificate.

```python
annihilator(hypergeometric2F1(a, b, c, z))
# theta^2 * (1 - z) - a * b * z + theta * (c - a * z - b * z - 1)
hyper_shift_reduce(hypergeometric2F1(a, b, c, z), (1, 0, 0))
# ShiftReduction(2F1([a + 1, b]; [c]; z) = [1, 1 / a] . ['F', 'θF']; 1 steps, divisor ['a = 0'])
contiguous_relation(hypergeometric2F1(a, b, c, z))
# (a - c) F(-1, 0, 0) + (a z - b z - 2 a + c) F(0, 0, 0) + (a - a z) F(1, 0, 0) = 0   (DLMF 15.5.11)
```

The planner uses these relations to evaluate outside the Euler-integral strip from an anchor inside it, and runs
long shifts as a three-term recurrence in the stable direction (forward, Olver or Miller, decided by a
Poincaré–Perron analysis) with an interval transfer-matrix certificate.

`hyper_simplify` rewrites special cases only when their preconditions are decided: terminating series,
elementary, Bessel, erf and incomplete-gamma forms, elliptic K/E, Gauss's sum at z = 1 (only if Re(c − a − b) > 0
is decided), Kummer at z = −1, the z = 1/2 theorems, and the Appell reductions of §8.

```python
hyper_simplify(hyper([1, 1], [2], z))                   # -log(1 - z) / z
hyper_simplify(hyper([R(1, 2), R(1, 2)], [2], 1))       # 4 / pi
```

## 5. The planner and `explain()`

`hyper_eval(expr, digits=30)` plans every head with numeric parameters and returns a `HyperResult`: `value` (a
Ball), `trust`, `plan`, `sheet`, `path`, `warnings`, `enclosure` (the exact ball), `relation` (the identity used,
when exact). `hyper_plan` returns the plan without running it.

```python
F = hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), 3 + I)
print(hyper_plan(F, digits=25).explain())
# chosen: arb_direct - predicted cost 71 us, digits lost ~0.0, trust numerically_enclosed
#   1. [evaluate] ... acb_hypgeom_2f1; transformations and continuation chosen by Arb (cut z in (1, inf), ...)
# alternatives:
#   - transformation: pruned, cost 137 us (lower bound): ...
#   - asymptotic: applicable, cost 14.2 ms: costlier than arb_direct: ...
#   - transport: applicable, cost 23.8 ms: costlier than arb_direct: certified ODE continuation (germ); ...
#   - divergent_summation: not_applicable: only for divergent series (p > q + 1)
#   - mpmath: rejected, cost 475 us: no enclosure (trust heuristic): needs certified=False
hyper_eval(F, digits=25).value       # 0.7125828224920944015556834 + 0.5270641107514945491503021 I
```

The edges of the representation graph:

| edge | what it does |
|---|---|
| `arb_direct` | Arb's own evaluation (acb_hypgeom, with the exact-integer-difference flags of 2F1) |
| `special_case` | a closed form from `hyper_simplify`, evaluated by Arb |
| `transformation` | an edge of the 2F1 transformation graph (DLMF 15.8) with its branch factors |
| `parameter_shifts` | an anchor in a good region plus exact contiguity / a certified stable recurrence |
| `transport` | the ODE germ along the principal (or given) path |
| `asymptotic` | Kummer U with Olver's bound; the convergent expansion of q+1Fq at ∞ |
| `resonant_limit` | 2F1 near 1 / ∞ at integer c − a − b / a − b: the combined logarithmic limit |
| `connection_value` | q+1Fq exactly at z = 1 from the connection matrix 0 → 1 |
| `unit_argument` | q+1Fq (p ≥ 3) with 0 < \|1 − z\| < 1/2: the Frobenius basis at 1 with certified constants |
| `divergent_summation` | p > q + 1 **only** with `summation="mb"` (certified for p = q + 2) or `"borel"` (heuristic) |
| `parameter_derivative` | derivative nodes at \|z\| ≥ 1: transport of the derivative's annihilator |
| `appell_series`, `pfaffian_transport` | the Appell graph (§8) |
| `mpmath` | a heuristic value, only with `certified=False` |

Options: `method=` forces an edge, `allow=[...]` restricts the set, `goal=` is `certified` (default),
`fast_float`, `continuation` (the germ) or `symbolic_relation` (routes that yield an exact relation), `path=`
selects a sheet, `cache=True` reuses plans for nearby inputs (`hyper_eval_batch`). Plans are deterministic and
replayable (`plan.replay()`, `plan.to_dict()`).

```python
G = hyper([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], R(999, 1000))
hyper_plan(G).method                        # 'unit_argument'
hyper_eval(G, digits=20).value              # 1.0207975732681804771...
D = substitute(diff(hyper([a, R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], 2), a), {a: R(1, 3)})
to_mathematica(D)     # Derivative[{1, 0, 0}, {0, 0}, 0][HypergeometricPFQ][{1/3, 1/2, 1/4}, {3/2, 7/4}, 2]
hyper_eval(D, digits=20).method             # 'parameter_derivative'  (0.14921362735986485 - 0.09284348681967835 I)
```

### Trust labels

| label | meaning |
|---|---|
| `symbolically_certified` | an exact value (an L0 fold, a closed form that is a number) |
| `numerically_enclosed` | a ball that provably contains the value (every Arb, transport, recurrence and series route) |
| `numerically_crosschecked` | agreement of independent numerical routes without a proof |
| `heuristic` | an estimate without a bound (mpmath, Borel sums, the FP64 fast path); warning `W_HEURISTIC` |

`certified=True` (the default) never returns a heuristic value: it raises `NoCertifiedMethod` when no route
delivers an enclosure. Warnings: `W_NEAR_SINGULAR` (a point or parameter next to a singular locus, precision
raised), `W_PRECISION` (an enclosure 0 ± r of a value too small to resolve: correct, but without relative
digits). `crosscheck=True` adds independent checks (Euler quadrature of a shift anchor, the series certificate,
Bühring's formula at z = 1, the other transport route).

## 6. Divergent series and Mellin–Barnes

A pFq with p > q + 1 has no value without a summation prescription, and the engine does not invent one:

```python
G = hyper([R(1, 3), R(1, 2)], [], R(-1, 2))
hyper_eval(G)                                  # raises NoCertifiedMethod (the plan says: pass summation=...)
hyper_eval(G, summation="mb", digits=20).value # 0.94002236639152328747...   (MB integral = (-1/z)^a U(a, 1+a-b, -1/z))
```

On the Stokes line z > 0 the MB value needs `direction="above"` or `"below"`. `hypergeom.hyper_mb_representation`
gives the Mellin–Barnes integral with its pole families (colliding poles and residues tracked exactly), and
`hyper_mb_deform` moves the contour.

## 7. ε-expansions

Parameters a₀ + αε, b₀ + βε with integer (or half-integer) base points expand into HPLs (letters 0, 1) with
rational prefactors, certified by the ε-hierarchy of the hypergeometric equation; at z = 1 into MZVs:

```python
hyper_epsilon_expand(hypergeometric2F1(1, e, 1 + e, z), e, 3)
# EpsilonExpansion(e^3 * hpl(z, 0, 0, 1) - e^2 * hpl(z, 0, 1) - e * log(1 - z) + 1 + O(e^4), symbolically_certified)
```

## 8. Appell functions

`appellF1` … `appellF4` are heads like the others. Values: the double series with a rigorous tail bound near the
origin; elsewhere the certified Pfaffian continuation (Gröbner basis of the Horn system in the θ-algebra, exact
integrability check, Taylor transport of the rank-3/4 system with majorant bounds) along the radial path. Plain
`evaluate(..., backend="arb")` does this through a hook into the multivariate layer, so Appell heads work inside
any expression.

```python
H = appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2))
evaluate(H, backend="arb", digits=30)       # 0.792059233955614154792410718810
hyper_plan(H).method                        # 'pfaffian_transport'
evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), 2, R(1, 2)), backend="arb", digits=20)
# 1.1293575330487460388 - 0.53641513130230899686 I     (on the cut x > 1: the limit from below, as Mathematica)
hyper_simplify(appellF1(a, b, c, R(5, 4), x, x))   # hypergeometric2F1(a, b + c, 5/4, x)   (F1 on the diagonal)
hyper_simplify(appellF2(a, b, c, b, R(3, 5), x, y))  # hypergeometric2F1(a, c, 3/5, y / (1 - x)) * (1 - x)^(-a)
```

**Conventions.** The principal value is the radial continuation of the series (the Mittag-Leffler star of the
origin). On a cut — a real point whose radial path meets the singular locus — the value is the limit from below
(Im x, Im y → 0−), which is Mathematica's convention for `AppellF1` and `Hypergeometric2F1`; a non-real point whose
radial path meets the locus raises `BranchRequired` (give `path=` to `hyper_eval`). For real x, y > 0 with
√x + √y > 1, F4's radial path meets the conic (1 − x − y)² = 4xy: `BranchRequired`. `hyper_simplify` applies only
reductions that hold on the whole principal sheet: F(x, 0) and F(0, y), F1 on x = y, F1 with a = c, F2 with
b_i = c_i, and Bailey's F4 product for real rational arguments.

**Where Mathematica differs.** In the comparison with Mathematica 15.0.1 (tests/fixtures/hypergeom/appell.json,
246 points) WolfSymb agrees to ≥ 28 digits at 47 (F1), 53 (F2), 47 (F3) and 50 (F4) points: everywhere inside the
series regions and at the real points outside them where Mathematica returns a number on the same sheet. The rest:

- `AppellF3` outside max(|x|, |y|) < 1: Mathematica is on another sheet at 15 of 16 real points (it differs from
  both lateral limits of the radial continuation; Euler-type integrals confirm WolfSymb to the quadrature's ~10
  digits). Off the real axis, at (2 − i, 3 + i), WolfSymb gives Maple's −1.8122092 + 0.3425970 i and Mathematica
  −3.7786647 + 3.9434886 i, the value after one more loop around y = 1 (Bezuglov et al. 2026, eq. 6.38).
- `AppellF1`: 5 points where Mathematica's 50-digit values are correct to only 9–26 digits (an independent
  Euler-integral quadrature confirms WolfSymb to 45 digits at (1/2, −9/4)); at (−2, −3/2) Mathematica's
  `N[AppellF1[1/3, 1/2, 2/7, 5/4, -2, -3/2], 20]` is off by 8·10⁻¹¹. One point (x = −15/4, y = 4 on the cut) is on
  another sheet in Mathematica.
- `AppellF4` outside √|x| + √|y| < 1: Mathematica returns the call unevaluated (or times out) at 19 of 21 points.

`multi_eval`, `multi_continue` and `multi_monodromy` (in `wolfsymb.hypergeom`) give the germs with their winding
vectors around every component of the singular locus, monodromy matrices of loops, and Lauricella F_D.

## 9. Fast floating point and plots

For plotting and large batches, `wolfsymb.hypergeom.fast` evaluates 0F1, 1F1, U, 2F1 and pFq on numpy arrays in
FP64 with an error estimate per point and Arb for the points whose estimate is too large (trust `heuristic` for
the fast points). `evaluate_batch(..., digits=12, backend="fast")` uses it when every output is such a head.
`viz.hyper_complex_plot`, `viz.hyper_plane` (paths and sheets), `viz.hyper_sheets`, `viz.hyper_riemann`,
`viz.hyper_monodromy_figure` draw the principal branch, its cuts, continuation paths and monodromy
(see `docs_external/hypergeometric-visual.md`).

## 10. Scripts and Mathematica

Scripts use camelCase names: `hyper`, `hyperEval`, `hyperSimplify`, `hyperPlan`, `hyperGerm`, `hyperContinue`,
`hyperMonodromy`, `hyperAsymptotic`, `hyperEpsilonExpand`, `hyperParameterLimit`, `hyperPoles`, `hyperLaurent`,
`contiguousRelation`, `hyperShiftReduce`, `annihilator`, `hypergeometricPFQDerivative`, `appellF1`…`appellF4`,
`hyperFast`, `hyperPlot`, `hyperPlane`, `hyperPathPlot`, `hyperSheets`, `hyperMonodromyPlot`, `hyperRiemann`,
`hyperExplorer`, `appellF1Slice`:

```
hyperPlan(hypergeometricPFQ({1/3, 1/2, 1/4}, {3/2, 7/4}, 999/1000), 20)
hyperContinue(hypergeometric2F1(1, 1, 2, z), {1/2, 1 + I, 2}, 15)     # 1.5707963267948966... I
N(appellF1(1/3, 1/2, 2/7, 5/4, -2, -3/2), 20)                         # 0.79205923395561415479
```

In Mathematica (`mathematica/WolfSymb.wl`), `WAppellF1` … `WAppellF4` and the other W-functions evaluate in
WolfSymb; derivative heads round-trip: `WD[HypergeometricPFQ[{a, 1/2, 1/4}, {3/2, b}, z], a]` returns Mathematica's
own `Derivative[{1, 0, 0}, {0, 0}, 0][HypergeometricPFQ][...]`, and `Derivative[...][Hypergeometric2F1]`,
`AppellF1` … `AppellF4` are read back into the native heads (also by the notebook converter `wolfsymb convert`).

## 11. Benchmarks H-B01 … H-B18

The benchmark programme of the specification (HGE-1 §13), with the status measured on an Apple M5 Max (Python
3.14, warm process, best of 3) on 2026-10-26. "Test" means the number is asserted by a unit test; "measured" means
a timing or accuracy run of this date; reference values come from Arb at independent precision, mpmath
(non-certified), and the Mathematica 15.0.1 fixtures.

| ID | benchmark | status | measured |
|---|---|---|---|
| H-B01 | 2F1, random complex z, 53 bit | implemented | FP64 fast path (HG6): 1.56·10⁵ points/s on one thread incl. fallbacks, 1.0·10⁶ on 18 cores, max relative error 7.7·10⁻¹⁴ vs Arb over 10⁴ adversarial points, 3.4 % recomputed by Arb; certified Arb at 17 digits 1.6·10⁴ values/s (max error 2.1·10⁻¹⁶ vs mpmath) |
| H-B02 | 2F1 at 100–5000 digits | implemented | Arb: 0.4 ms (100 d), 64–74 ms (1000 d), 0.97 s (5000 d), 186 MB peak; certified balls. Gap: `HyperResult` radii saturate at 2⁻¹⁰⁰⁰ above ~300 digits (midpoints are right) |
| H-B03 | z ≈ 1, integer / near-integer c − a − b | implemented | 60 cases (c − a − b ∈ {0, ±1, ±2}, exact and +10⁻²⁰, z up to 1 − 10⁻¹⁰): ≥ 54.3 digits at 50 requested; forced resonant limit 61 digits in 2–6 ms; test: m = 0, ±1, ±2 to 10⁻¹⁰⁵ |
| H-B04 | z ≈ ∞, integer / near-integer a − b | implemented | 64 cases (z = −10⁶ … 10⁸ + 10⁸ i): ≥ 54.4 digits at 50; resonant limit 61 digits in 1–19 ms |
| H-B05 | terminating / singular parameters | implemented | 162-case grid: 90/90 polynomials exact, 72/72 genuine poles raise ParameterPole, 162/162 regularized values finite and correct to 10⁻²⁵; 0 misclassifications |
| H-B06 | outside the Euler strip, 1–1000 shifts | implemented | HGE §5.3 example to 80 digits (Euler anchor, 4.4 ms vs Arb 0.24 ms); c − n out of strip: 5 / 19 / 92 / 1037 ms for n = 1 / 10 / 100 / 1000 (41 digits); minimal solution (1000 steps) certified in 52 ms; parameter ladders n ≤ 200 4.5× faster than Arb; test: all 1331 shifts in [−5, 5]³ to 10⁻⁴⁰ |
| H-B07 | large parameters at fixed z | partial | 64 cases (parameters up to 10⁴, 2000 + 300 i): 48 values in median 1 ms (≤ 88 ms), ≥ 34 digits; values beyond 10³⁰⁸ now handled (fixed in this release); 4 U values ~10⁻¹¹⁴⁰ come back as 0 ± r with warning W_PRECISION (Arb's enclosure has no relative digits) |
| H-B08 | Kummer M, U, large z across sectors | implemented | 288 points (\|z\| ≤ 400, 16 directions, U's cut): ≥ 34.3 digits at 30 (Arb); the engine's own Olver-bounded U expansion certifies 36/96 points in its sector and refuses the rest |
| H-B09 | 3F2, q+1Fq near unit argument | implemented | test corpus: 61 certified values (3F2 with s generic, 0, 1, 2, −1/2; 4F3; 5F4) ≥ 25 digits vs mpmath; new `unit_argument` route: 1.2–3.5 ms at \|1 − z\| ≤ 0.3 (cached connection) vs 32–211 ms by transport; 3F2 at 0.999 to 50 digits 13× faster than Arb's series |
| H-B10 | 100+ identities | partial | 22 special-case rules (41 cases), 1331 contiguity reductions (25 exactly certified), DLMF 15.5.11, transformation edges, 7 Appell reduction rules checked numerically inside and outside the series regions; no single 100-identity certified-count benchmark yet |
| H-B11 | monodromy around 0, 1, ∞ | implemented | 2F1(1, 1; 2; z) loop to 10⁻¹¹⁴ (0.23 s); local monodromies e^{2πiλ} to 28 digits; g∞ g₁ g₀ = I enclosed |
| H-B12 | MB integrals with colliding poles | implemented | double poles of 2F1(a, a; c; z): residues vs Arb 22 digits, quadrature 18 digits; 3F2 with double and triple collisions 20 digits vs transport |
| H-B13 | Appell F1, F2, F4 outside the series | implemented | Pfaffian transport at 30 digits: F1 30–60 ms, F2 0.3–0.6 s, F4 0.25–1.2 s; Mathematica comparison 47/53/47/50 points per head ≥ 28 digits (§8); reductions to 2F1 to 58–60 digits |
| H-B14 | Appell complex loops | implemented | F1 loop around x = 1: eigenvalues {1, 1, e^{2πi(c − a − b1)}} to 10⁻²⁰; F2, F4 loops: det M matches the exponent formula to 10⁻²⁰; homotopic paths agree, non-homotopic differ |
| H-B15 | Horn / Lauricella cases from 2026 papers | partial | HyperPrecision F2 values (14 digits vs their 15-digit table), Bezuglov et al. F3 sheets (Maple / Mathematica / P3), Lauricella F_D in 3 variables; two papers only |
| H-B16 | ε-expansions through weight 4–6 | partial | weight ≤ 4 symbolically certified (2F1(aε, bε; 1 + cε; z), Dixon 3F2 at 1, Li family); weights 5–6 not yet |
| H-B17 | 10,000 nearby evaluations | implemented | fast path 1.9·10⁵/s vectorised; certified planner with plan cache 4.1·10³/s at 30 digits (10⁴ values, 9,998 cache hits); `api.evaluate` without planning 1.0·10⁴/s |
| H-B18 | independent check of certified results | partial | `crosscheck=True` routes (Euler quadrature, series certificates, Olver vs Miller, Bühring, two transport routes), Arb at two precisions (47 points), forced routes over the 341-point Mathematica corpus each ≥ 48.9 digits; no false-claim-rate statistic yet |

Reproduce: the tests named in `tests/unit/test_hypergeom_*.py` (they carry the benchmark IDs), the H-B01 harness
`tests/benchmarks/hypergeom_bench.py`, and the Mathematica fixtures `tests/fixtures/hypergeom/*.json`.

## References

F. Johansson, *Computing hypergeometric functions rigorously*, ACM TOMS 45 (2019) — Arb's acb_hypgeom. M. Mezzarobba,
NumGfun (ISSAC 2010) and arXiv:1607.01967 — certified holonomic continuation. W. Bühring, SIAM J. Math. Anal. 18
(1987) — q+1Fq at unit argument. F. W. J. Olver, J. Res. NBS 71B (1967); W. Gautschi, SIAM Rev. 9 (1967) — stable
recurrences. NIST DLMF chapters 13, 15, 16. S. Banik, S. Bera, *HyperPrecision* (arXiv:2605.30216, 2026); M. A.
Bezuglov, B. A. Kniehl, A. I. Onishchenko, O. L. Veretin, Nucl. Phys. B 1030 (2026) 117627 — multivariate
continuation. J. Horn, Math. Ann. 34 (1889); H. M. Srivastava, P. W. Karlsson, *Multiple Gaussian Hypergeometric
Series* (1985).

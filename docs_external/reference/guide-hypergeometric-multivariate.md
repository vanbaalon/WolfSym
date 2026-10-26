# Multivariate hypergeometric functions (Appell, Lauricella, Horn)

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

## Series and families

- [`hypergeom.horn_series`](hypergeom.horn_series.md) — the Horn series Σ c_n z^n with c_0 = base_coefficient and c_{n+e_i}/c_n = coefficient_ratio[n_i].
- [`hypergeom.appell_f1`](hypergeom.appell_f1.md) — Appell F1(a; b1, b2; c; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n as a Horn series (parameters left out stay symbolic).
- [`hypergeom.appell_f2`](hypergeom.appell_f2.md) — Appell F2(a; b1, b2; c1, c2; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c1)_m(c2)_n m! n!) x^m y^n.
- [`hypergeom.appell_f3`](hypergeom.appell_f3.md) — Appell F3(a1, a2; b1, b2; c; x, y) = Σ (a1)_m(a2)_n(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n.
- [`hypergeom.appell_f4`](hypergeom.appell_f4.md) — Appell F4(a, b; c1, c2; x, y) = Σ (a)_{m+n}(b)_{m+n}/((c1)_m(c2)_n m! n!) x^m y^n.
- [`hypergeom.lauricella_fd`](hypergeom.lauricella_fd.md) — Lauricella F_D^(d)(a; b_1..b_d; c; z_1..z_d) = Σ (a)_{|n|} Π(b_i)_{n_i}/((c)_{|n|} Π n_i!) z^n (b a list of d parameters).

## Holonomic data

- [`hypergeom.horn_pfaffian_system`](hypergeom.horn_pfaffian_system.md) — the Pfaffian system dY/dz_i = A_i Y of the Horn series H for Y = (θ^s F) over the standard monomials.
- [`hypergeom.HornSeries`](hypergeom.HornSeries.md) — the Horn series object (see horn_series); holds the operators, Gröbner basis and Pfaffian system.
- [`hypergeom.PfaffianSystem`](hypergeom.PfaffianSystem.md) — a Pfaffian system from explicit matrices A_i (dY/dz_i = A_i Y), for systems not built from ratios.

## Values and continuation

- [`hypergeom.multi_eval`](hypergeom.multi_eval.md) — the certified value of the Horn function H at the exact point (principal sheet: radial continuation), as a HyperResult.
- [`hypergeom.multi_germ`](hypergeom.multi_germ.md) — the principal germ (MultiGerm) of H at the point.
- [`hypergeom.multi_continue`](hypergeom.multi_continue.md) — the germ continued along the exact polygon path (path[0] = germ.point); the value is recomputed along the whole path from the series point.
- [`hypergeom.MultiGerm`](hypergeom.MultiGerm.md) — a certified germ: point, Y = (θ^s F) balls, value, path, winding numbers.

## Monodromy and paths

- [`hypergeom.multi_monodromy`](hypergeom.multi_monodromy.md) — the transport matrix M of the closed exact polygon loop (Y(end) = M Y(start)), its winding numbers, and F before and after the loop.
- [`hypergeom.multi_transport`](hypergeom.multi_transport.md) — the certified transport matrix T(path) of the Pfaffian system of H (Y(end) = T Y(start)).
- [`hypergeom.multi_loop`](hypergeom.multi_loop.md) — a lasso in one coordinate (the others fixed at base): to the circle around ``around``, once around (counterclockwise), and back.
- [`hypergeom.multi_path`](hypergeom.multi_path.md) — an exact polygon (list of points of exact Gaussian rationals).

## Sheets and homotopy classes (F1)

- [`hypergeom.sheets.loop_class`](hypergeom.sheets.loop_class.md) — the homotopy class (PathClass) of a closed exact polygon in the complement of the Appell F1 arrangement, conjugated to the base point b* = (i/8, 1/16 + i/4).
- [`hypergeom.sheets.PathClass`](hypergeom.sheets.PathClass.md) — the class of a loop at b*: ``images`` (Artin automorphism, the exact invariant compared by ==), ``fiber``/``base`` words, ``text``, ``trivial``, ``local``, ``braid``.
- [`hypergeom.sheets.compare_germs`](hypergeom.sheets.compare_germs.md) — decide whether two germs of F1 at the same point are the same germ (also ``g1.same_sheet(g2)``): a SheetDecision.
- [`hypergeom.sheets.same_continuation`](hypergeom.sheets.same_continuation.md) — do two exact polygons with common endpoints continue the whole solution space of the Appell F1 system in the same way? A SheetDecision (verdict, reason, homotopic, loop, digits).

## Tutorial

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

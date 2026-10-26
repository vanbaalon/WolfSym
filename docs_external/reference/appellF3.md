# appellF3

> `appellF3(a1, a2, b1, b2, c, x, y)`  
> Appell's F3(a1, a2; b1, b2; c; x, y) = Σ (a1)_m(a2)_n(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n (Mathematica AppellF3).

*Module:* `wolfsymb`

## Details

- Singular locus x y (x − 1)(y − 1)(x y − x − y) = 0. Mathematica's AppellF3 outside max(|x|, |y|) < 1 is often another sheet: at (2 − i, 3 + i) the radial value is Maple's −1.8122092 + 0.3425970 i, Mathematica prints −3.7786647 + 3.9434886 i (one more loop around y = 1; Bezuglov et al. 2026); on 15 of 16 real comparison points outside the unit bidisk Mathematica disagrees with both lateral limits of the radial continuation, which Euler-type integrals confirm.
- Principal value: the continuation of the double series along the radial path s (x, y), 0 < s <= 1 (the Mittag-Leffler star of the origin). On a cut (a real point whose radial path meets the singular locus) the value is the limit from below (Im x, Im y -> 0-), as Mathematica's AppellF1 and Hypergeometric2F1; a non-real point whose radial path meets the locus raises BranchRequired (give a path to hyper_eval).
- evaluate(..., backend='arb'): the double series (certified tail) when G max(|x|, |y|) <= 3/4 (G = 1 for F1, F3; 2 for F2; 4 for F4), otherwise the certified Pfaffian continuation (exact Gaussian-rational arguments); hyper_eval/hyper_plan explain the route (special_case, appell_series, pfaffian_transport, mpmath).
- d/dx, d/dy are the Appell derivative formulas (a parameter raised by one); derivatives in the parameters are derivative heads. hyper_simplify reduces to 2F1 where an identity holds on the whole principal sheet (hypergeom.appell.RULES). Mathematica `AppellFk[...]` both ways, LaTeX F_k(...), FacetIR/CBOR/scripts use the native name.

## Examples

### Basic examples

```python
evaluate(appellF3(1, R(1, 2), R(1, 3), R(1, 4), R(1, 5), 2 - I, 3 + I), backend='arb', digits=15)
```
```text
= -1.81220920376590 + 0.342597012709677*I
```

```python
diff(appellF3(a, b, b1, b2, c, x, y), x)
```
```text
= a * b1 * appellF3(a + 1, b, b1 + 1, b2, c + 1, x, y) / c
```

```python
hyper_simplify(appellF3(a, b, b1, b2, c, 0, y))
```
```text
= hypergeometric2F1(b, b2, c, y)
```

### Scripts

```ws
N(appellF3(1, 1/2, 1/3, 1/4, 1/5, 1/3, -1/4), 15)
```
```text
1.72467400819714
```

## Errors

- `E_BRANCH_REQUIRED`: a non-real point whose radial path meets the singular locus
- `E_PARAMETER_POLE`: a lower parameter at a non-positive integer
- `E_NO_CERTIFIED_METHOD`: symbolic or non-rational arguments outside the series region, a point on a singular component not through the origin

## Algorithms and credits

- Values: the double series with a rigorous tail bound (cpp/holonomic/pfaffian.hpp horn_sum) near the origin;
  elsewhere the HG5 Pfaffian continuation (wolfsymb.hypergeom.multi: Gröbner basis in the θ-algebra, exact
  integrability check, certified Taylor transport with majorant bounds; M. Mezzarobba's NumGfun design) along the
  radial path, called by the C++ evaluator through the numeric hook of wolfsymb.hypergeom.appell.
- Identities: DLMF 16.13 (definitions, derivatives), 16.16 (reductions; Bailey's F4 product 16.16.6).
- Oracle: Mathematica 15.0.1 (tests/fixtures/hypergeom/appell.json: 47/53/47/50 agreeing points for F1/F2/F3/F4 at
  >= 28 digits; the disagreements are documented: Mathematica inaccurate (F1, 5 points, 9-26 digits), Mathematica's
  AppellF3 on another sheet outside the unit bidisk (15 real points; Euler-integral quadratures confirm WolfSymb),
  Mathematica unevaluated (F4 outside its series region)).

## Related functions

[`hyper_eval`](hyper_eval.md) · [`hyper_simplify`](hyper_simplify.md) · [`hypergeom.multi_eval`](hypergeom.multi_eval.md) · [`hypergeometric2F1`](hypergeometric2F1.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md) · [Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)

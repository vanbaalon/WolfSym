# appellF4

> `appellF4(a, b, c1, c2, x, y)`  
> Appell's F4(a, b; c1, c2; x, y) = Σ (a)_{m+n}(b)_{m+n}/((c1)_m (c2)_n m! n!) x^m y^n (Mathematica AppellF4).

*Module:* `wolfsymb`

## Details

- Convergence √|x| + √|y| < 1; singular locus x y ((1 − x − y)² − 4 x y) = 0; real x, y > 0 with √x + √y > 1 raise BranchRequired (the radial path meets the conic). Bailey's reduction F4(a, b; c, a + b − c + 1; X(1 − Y), Y(1 − X)) = 2F1(a, b; c; X) 2F1(a, b; a + b − c + 1; Y) is applied by hyper_simplify for real rational x, y on the principal sheet.
- Principal value: the continuation of the double series along the radial path s (x, y), 0 < s <= 1 (the Mittag-Leffler star of the origin). On a cut (a real point whose radial path meets the singular locus) the value is the limit from below (Im x, Im y -> 0-), as Mathematica's AppellF1 and Hypergeometric2F1; a non-real point whose radial path meets the locus raises BranchRequired (give a path to hyper_eval).
- evaluate(..., backend='arb'): the double series (certified tail) when G max(|x|, |y|) <= 3/4 (G = 1 for F1, F3; 2 for F2; 4 for F4), otherwise the certified Pfaffian continuation (exact Gaussian-rational arguments); hyper_eval/hyper_plan explain the route (special_case, appell_series, pfaffian_transport, mpmath).
- d/dx, d/dy are the Appell derivative formulas (a parameter raised by one); derivatives in the parameters are derivative heads. hyper_simplify reduces to 2F1 where an identity holds on the whole principal sheet (hypergeom.appell.RULES). Mathematica `AppellFk[...]` both ways, LaTeX F_k(...), FacetIR/CBOR/scripts use the native name.

## Examples

### Basic examples

```python
evaluate(appellF4(R(1, 3), R(2, 5), R(3, 4), R(5, 6), R(1, 10), R(1, 20)), backend='arb', digits=25)
```
```text
= 1.029601174612712449042081
```

```python
evaluate(appellF4(R(1, 3), R(2, 5), R(3, 4), R(5, 6), -3, -2), backend='arb', digits=20)
```
```text
= 0.76447676326661975138
```

```python
hyper_simplify(appellF4(R(1, 3), R(2, 5), R(3, 4), R(59, 60), R(-1, 2), R(1, 5)))
```
```text
= hypergeometric2F1(1/3, 2/5, 3/4, (3/10 - sqrt(11) * sqrt(19) / 10) / 2) * hypergeometric2F1(1/3, 2/5, 59/60, (17/10 - sqrt(11) * sqrt(19) / 10) / 2)
```

### Scripts

```ws
N(appellF4(1/3, 2/5, 3/4, 5/6, -3, -2), 15)
```
```text
0.764476763266620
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

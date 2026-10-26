# appellF1

> `appellF1(a, b1, b2, c, x, y)`  
> Appell's F1(a; b1, b2; c; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n (Mathematica AppellF1).

*Module:* `wolfsymb`

## Details

- Singular locus x y (x − 1)(y − 1)(x − y) = 0; the principal sheet is (C ∖ [1, ∞))² with the cuts approached from below. Reductions: F1(x, 0) = 2F1(a, b1; c; x), F1(x, x) = 2F1(a, b1 + b2; c; x), F1(a; b1, b2; a; x, y) = (1 − x)^(−b1) (1 − y)^(−b2).
- Principal value: the continuation of the double series along the radial path s (x, y), 0 < s <= 1 (the Mittag-Leffler star of the origin). On a cut (a real point whose radial path meets the singular locus) the value is the limit from below (Im x, Im y -> 0-), as Mathematica's AppellF1 and Hypergeometric2F1; a non-real point whose radial path meets the locus raises BranchRequired (give a path to hyper_eval).
- evaluate(..., backend='arb'): the double series (certified tail) when G max(|x|, |y|) <= 3/4 (G = 1 for F1, F3; 2 for F2; 4 for F4), otherwise the certified Pfaffian continuation (exact Gaussian-rational arguments); hyper_eval/hyper_plan explain the route (special_case, appell_series, pfaffian_transport, mpmath).
- d/dx, d/dy are the Appell derivative formulas (a parameter raised by one); derivatives in the parameters are derivative heads. hyper_simplify reduces to 2F1 where an identity holds on the whole principal sheet (hypergeom.appell.RULES). Mathematica `AppellFk[...]` both ways, LaTeX F_k(...), FacetIR/CBOR/scripts use the native name.

## Examples

### Basic examples

```python
appellF1(a, b1, b2, c, 0, 0)
```
```text
= 1
```

```python
diff(appellF1(a, b1, b2, c, x, y), x)
```
```text
= a * b1 * appellF1(a + 1, b1 + 1, b2, c + 1, x, y) / c
```

```python
evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), R(1, 10), R(1, 20)), backend='arb', digits=30)
```
```text
= 1.01797038286459833966779461771
```

```python
evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2)), backend='arb', digits=30)
```
```text
= 0.792059233955614154792410718810
```

### Scope

```python
# on the cut x > 1: the limit from below, as Mathematica
evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), 2, R(1, 2)), backend='arb', digits=20)
```
```text
= 1.1293575330487460388 + -0.53641513130230899686*I
```

```python
print(hyper_eval(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2)), digits=20).explain())
```
```text
plan for appellF1(1/3, 1/2, 2/7, 5/4, -2, -3/2): 20 digits, goal=certified, method=auto
chosen: pfaffian_transport - predicted cost 6.6 ms, digits lost ~0.0, trust numerically_enclosed
  why: certified multivariate continuation (HG5)
  1. [series] theta-vector (theta^s F) over the standard monomials at a scaled start point, certified tail bound
  2. [transport] certified Taylor transport of the rank-3 Pfaffian system (cpp/holonomic/pfaffian)
      identity: dY/dz_i = A_i Y, integrable (checked exactly, horn.py)
      assumptions: the path avoids the singular locus
      branch: the radial path s (x, y), 0 < s <= 1 (principal sheet; BranchRequired if it meets the singular locus)
alternatives:
  - special_case: not_applicable: no exact reduction to 2F1 applies (RULES)
  - appell_series: not_applicable: g = 2 > 0.75: outside the comfortable region of the double series' tail bound
  - mpmath: rejected, cost 2.4 ms: no enclosure (trust heuristic): needs certified=False
```

```python
to_mathematica(appellF1(a, b1, b2, c, x, y)), latex(appellF1(a, b1, b2, c, x, y))
```
```text
= ('AppellF1[a, b1, b2, c, x, y]', 'F_{1}\\left(a; \\mathrm{b1}, \\mathrm{b2}; c; x, y\\right)')
```

```python
from_mathematica('Derivative[0, 0, 0, 0, 1, 0][AppellF1][a, b1, b2, c, x, y]')
```
```text
= a * b1 * appellF1(a + 1, b1 + 1, b2, c + 1, x, y) / c
```

### Properties and relations

```python
hyper_simplify(appellF1(a, b1, b2, c, x, x))
```
```text
= hypergeometric2F1(a, b1 + b2, c, x)
```

```python
hyper_simplify(appellF1(a, b1, b2, a, x, y))
```
```text
= (1 - x)^(-b1) * (1 - y)^(-b2)
```

```python
diff(appellF1(a, b1, b2, c, x, y), a)
```
```text
= diff[a](appellF1(a, b1, b2, c, x, y))
```

### Possible issues

```python
# raises: c = -1 is a pole of the double series
evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), -1, R(1, 3), R(1, 4)), backend='arb')
```
```text
! ParameterPole: horn_sum: a lower parameter is a non-positive integer
```

### Scripts

```ws
appellF1(a, b1, b2, c, x, 0)
hyperSimplify(appellF1(a, b1, b2, c, x, 0))
N(appellF1(1/3, 1/2, 2/7, 5/4, -2, -3/2), 20)
```
```text
appellF1(a, b1, b2, c, x, 0)
hypergeometric2F1(a, b1, c, x)
0.79205923395561415479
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

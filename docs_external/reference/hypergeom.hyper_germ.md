# hypergeom.hyper_germ

> `hypergeom.hyper_germ(F, at=z0, digits=30)`  
> the principal germ of the hypergeometric function F at the exact point z0: the certified jet (F, F', …), its path from the root and its sheet.
>
> `hypergeom.hyper_germ(F, path=P)`  
> the principal germ at P.start continued along P.

*Module:* `wolfsymb.hypergeom`

## Details

- The root of a pFq (p ≤ q + 1) is the series at 0 (the exponent-0 element of the Frobenius basis there); the principal path is the segment from 0, passing below z = 1 for real z > 1 (Mathematica's branch). The value is computed by certified transport, independently of the Arb evaluator of the heads.
- U(a, b, z): Arb's principal value (continuous from above on the cut z < 0) at the point; other sheets by transport.
- Parameters must be numeric (exact or closed numeric expressions).

## Examples

### Basic examples

```python
g = hyper_germ(F, at=rational(1, 2), digits=40)
g.value
```
```text
= [1.38629436111989061883446424291635313615100026872051051 +/- 6.08e-54] + [+/- 5.15e-57]*I
```

```python
g.sheet
```
```text
= Sheet(z = 1/2, trivial word (principal))
```

```python
g.jet
```
```text
= [CBall([1.38629436111989061883446424291635313615100026872051051 +/- 6.08e-54] + [+/- 5.15e-57]*I), CBall([1.227411277760218762331071514167293727697999462558979 +/- 2.04e-53] + [+/- 2.06e-56]*I)]
```

### Scope

```python
# on the cut z > 1: the limit from below
hyper_germ(F, at=2, digits=20).value
```
```text
= [+/- 7.06e-43] + [-1.570796326794896619231321691639751442098585 +/- 7.06e-43]*I
```

```python
G = hypergeometric2F1(rational(1, 3), rational(-2, 7), rational(5, 4), z)
g = hyper_germ(G, at=10*I, digits=30)
g.value.agrees(arb_jet(G, 10*I, 1, 40)[0], 30)
```
```text
= True
```

```python
hyper_germ(hypergeometricPFQ([rational(1, 2), rational(1, 3), rational(1, 5)], [rational(7, 4), rational(3, 2)], z), at=-3 + 2*I, digits=20).value
```
```text
= [0.9711039809342552232184474457056694553 +/- 7.07e-37] + [0.013401153824367125143185735413828754 +/- 7.07e-37]*I
```

### Options

```python
hyper_germ(F, at=rational(1, 2), branch='principal', digits=15).value
```
```text
= [1.3862943611198906188344642429 +/- 5.86e-29] + [+/- 5.74e-32]*I
```

```python
# path=: the principal germ at path.start, continued along the path
hyper_germ(F, path=ContinuationPath([rational(1, 2), 1 + I/2, 2]), digits=15).value
```
```text
= [+/- 4.10e-29] + [1.5707963267948966192313216916 +/- 4.10e-29]*I
```

### Properties and relations

```python
print(hyper_germ(F, at=-2*I, digits=20).explain())
```
```text
1. root: the series at 0 = the exponent-0 element of the Frobenius basis at 0 (Frobenius basis at 0: t^(-1), t^(0); t = z - 0; principal t^mu and log t (arg t in (-pi, pi]) where the basis meets the path), evaluated at z = -1023/2048*I with a certified tail bound
2. certified Taylor transport of the jet along -1023/2048*I -> -2*I (coefficient recurrence, majorant tail bounds, steps inside the disks of convergence)
3. working precision 204 bits, 4 Taylor steps, up to 306 terms; 20 digits requested
```

### Possible issues

```python
try:
    hyper_germ(F, at=1)
except Exception as e:
    print(type(e).__name__)
```
```text
UnsupportedDomainError
```

### Scripts

```ws
hyperGerm(hypergeometric2F1(1/3, 1/2, 1/5, z), 1/2, 20)
```
```text
1.732780755293904267292662922808043338611
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `at` |  | `None` | the exact point z0 (default: F's own argument when it is a number) |
| `path` |  | `None` | continue the principal germ at path.start along this ContinuationPath (as hyper_continue) |
| `branch` | str | `'principal'` | only 'principal' without a path: the value continuous from below on the cut of q+1Fq (from above for U); other sheets need a path |
| `digits` | int | `30` | correct significant digits of numerical results |

## Errors

- `E_UNSUPPORTED_DOMAIN`: a singular point, a path through one, or symbolic parameters
- `E_PARAMETER_POLE`: a lower parameter at a pole of the ordinary function
- `E_NO_CERTIFIED_METHOD`: a divergent pFq (p > q + 1)
- `E_BRANCH_REQUIRED`: branch other than 'principal' without a path

## Algorithms and credits

- Ordinary points: Taylor expansion of the jet basis by the coefficient recurrence of sum p_k(z) D^k; the
  coefficients are computed in floating point and the error f - f_N is bounded through the residual
  q = L f_N with the majorant method (Cauchy majorant of the companion system in scaled coordinates
  s^i f^(i), the majorant equation solved in closed form), so the bound covers truncation and rounding.
  Steps stay inside a certified disk free of zeros of the leading coefficient (Braess–Hadeler inclusion of
  the roots) with a safety factor; transition matrices are multiplied along the polygon; the working precision
  is raised until the requested digits are reached.
- Regular singular points: the canonical Frobenius basis t^(λ+n_i) log^k(t)/k! + … from the θ-form
  Σ t^j Q_j(θ) (logarithms when indicial roots differ by integers, decided exactly), with a geometric majorant
  of the coefficient vectors beyond the last indicial root and Cauchy bounds for the derivatives.
- Homotopy classes: the reduced word of ray crossings (one ray per finite singular point) in the free group.
- M. Mezzarobba, *NumGfun: a package for numerical and analytic computation with D-finite functions*, ISSAC
  2010, [arXiv:1002.3077](https://arxiv.org/abs/1002.3077); *Rigorous multiple-precision evaluation of
  D-finite functions in SageMath*, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967); *Truncation bounds for
  differentially finite series*, Ann. H. Lebesgue 2 (2019). D. Braess, K. P. Hadeler, *Simultaneous inclusion
  of the zeros of a polynomial*, Numer. Math. 21 (1973). Arb/FLINT ball arithmetic (F. Johansson).

## Related functions

[`hypergeom.hyper_continue`](hypergeom.hyper_continue.md) · [`hypergeom.Germ`](hypergeom.Germ.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

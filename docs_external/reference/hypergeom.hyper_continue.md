# hypergeom.hyper_continue

> `hypergeom.hyper_continue(germ, path, digits=None)`  
> the germ continued along an exact ContinuationPath starting at its point; the sheet records the path class (germs at the same point with non-homotopic paths are unequal).
>
> `hypergeom.hyper_continue(F, path)`  
> the principal germ of F at path.start, continued.

*Module:* `wolfsymb.hypergeom`

## Details

- Values are recomputed from the root along the whole path at the requested precision, so chained continuations do not lose accuracy.
- The sheet is the reduced word of loops around the singular points (one ray per point).

## Examples

### Basic examples

```python
g = hyper_germ(F, at=rational(1, 2), digits=60)
loop = ContinuationPath.circle(centre=1, through=rational(1, 2))
g1 = hyper_continue(g, loop, digits=60)
g1.value - g.value
```
```text
= [+/- 5.97e-74] + [-12.56637061435917295385057353311801153678867759750042328389977836923126562514484 +/- 1.73e-78]*I
```

```python
with mpmath.workdps(80):
    print((g1.value - g.value).agrees(-4 * mpmath.pi * 1j, 55))
```
```text
True
```

```python
g1.sheet, g1 == g
```
```text
= (Sheet(z = 1/2, g[1]), False)
```

### Scope

```python
# above versus below the cut: conjugate values
up = hyper_continue(F, ContinuationPath.to(2, start=rational(1, 2), passing='above_1'), digits=20)
lo = hyper_continue(F, ContinuationPath.to(2, start=rational(1, 2), passing='below_1'), digits=20)
up.value, lo.value, up.value.overlaps(lo.value.conjugate())
```
```text
= (CBall([+/- 1.36e-36] + [1.570796326794896619231321691639751442 +/- 1.36e-36]*I), CBall([+/- 1.36e-36] + [-1.570796326794896619231321691639751442 +/- 1.36e-36]*I), True)
```

### Options

```python
hyper_continue(F, ContinuationPath([0, -I, 2]), precision_bits=80).value
```
```text
= [+/- 8.67e-39] + [-1.5707963267948966192313216916397514421 +/- 8.67e-39]*I
```

### Properties and relations

```python
back = hyper_continue(g1, loop.reversed(), digits=60)
back == g
```
```text
= True
```

### Scripts

```ws
hyperContinue(hypergeometric2F1(1, 1, 2, z), {1/2, 1 + I, 2}, 20)
hyperContinue(hypergeometric2F1(1, 1, 2, z), {1/2, 1 - I, 2}, 20)
```
```text
-1.944692274331606783482520016806288825184454e-62 + 1.570796326794896619231321691639751442098585*I
-1.944692274331606783482520016806288825184454e-62 + -1.570796326794896619231321691639751442098585*I
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int \| None | `None` | correct digits of the jet at the end (default: the germ's digits) |
| `precision_bits` | int \| None | `None` | the same target in bits (used when digits is not given) |

## Errors

- `E_UNSUPPORTED_DOMAIN`: the path does not start at the germ, or passes through a singular point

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

[`hypergeom.hyper_germ`](hypergeom.hyper_germ.md) · [`hypergeom.ContinuationPath`](hypergeom.ContinuationPath.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

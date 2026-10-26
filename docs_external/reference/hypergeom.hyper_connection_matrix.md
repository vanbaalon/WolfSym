# hypergeom.hyper_connection_matrix

> `hypergeom.hyper_connection_matrix(F, from_=0, to=1, path=None, digits=30)`  
> the certified matrix expressing the local basis at from_ in the local basis at to (Frobenius bases at singular points, jets at ordinary points).

*Module:* `wolfsymb.hypergeom`

## Details

- Default paths: the segment between finite points; to/from infinity along the negative real axis (where (−z)^(−a) is principal).
- Bases: `hyper_system(F).local_basis(point)` (t = z at 0, t = 1 − z at 1, t = −1/z at ∞).

## Examples

### Basic examples

```python
G = hypergeometric2F1(rational(1, 3), rational(-2, 7), rational(5, 4), z)
C = hyper_connection_matrix(G, 0, 1, digits=20)
C.matrix
```
```text
= BallMatrix(
  [[0.922851870080262039448921166617208 +/- 9.31e-34] + [+/- 5.47e-37]*I, [0.8873638451675194361499818797894132 +/- 8.81e-34] + [+/- 3.32e-37]*I],
  [[-0.143520219288586797596703351815626 +/- 9.04e-34] + [+/- 7.13e-37]*I, [-0.363303642324801705243185439150928 +/- 9.77e-34] + [+/- 4.37e-37]*I])
```

```python
print(C.explain())
```
```text
from: Frobenius basis at 0: t^(-1/4), t^(0); t = z - 0; principal t^mu and log t (arg t in (-pi, pi]) where the basis meets the path
to: Frobenius basis at 1: t^(0), t^(101/84); t = -1*(z - 1); principal t^mu and log t (arg t in (-pi, pi]) where the basis meets the path
path: ContinuationPath(0 -> 1)
Taylor steps: 1, working precision 115 bits, 20 digits requested
```

```python
# from_=, to=, path=: around the other side of 0 to infinity
hyper_connection_matrix(G, from_=0, to='infinity', path=[0, -I, Infinity(-1)], digits=15).matrix
```
```text
= BallMatrix(
  [[0.121188106517893647377 +/- 5.61e-22] + [0.121188106517893647377 +/- 5.61e-22]*I, [0.5514157061807028867848 +/- 3.97e-22] + [+/- 3.97e-22]*I],
  [[0.6770758034053082249552 +/- 4.21e-22] + [0.6770758034053082249552 +/- 4.21e-22]*I, [0.7243935139701323209799 +/- 2.98e-22] + [+/- 2.98e-22]*I])
```

```python
# the series F (second element at 0) in the basis at 1: DLMF 15.10.21's Gamma quotients
with mpmath.workdps(30):
    a, b, c = mpmath.mpf(1)/3, mpmath.mpf(-2)/7, mpmath.mpf(5)/4
    print(C[0, 1].agrees(mpmath.gamma(c)*mpmath.gamma(c-a-b)/(mpmath.gamma(c-a)*mpmath.gamma(c-b)), 18))
```
```text
True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `from_` |  | `0` | ``from_``/``to``: a singular point (0, 1, "infinity") — its canonical Frobenius basis (``hyper_system(F) .local_basis(point)``) — or an ordinary point (the jet basis there). |
| `to` |  | `1` | ``from_``/``to``: a singular point (0, 1, "infinity") — its canonical Frobenius basis (``hyper_system(F) .local_basis(point)``) — or an ordinary point (the jet basis there). |
| `path` |  | `None` |  |
| `digits` | int | `30` | correct significant digits of numerical results |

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

[`hypergeom.hyper_monodromy`](hypergeom.hyper_monodromy.md) · [`hypergeom.LocalBasis`](hypergeom.LocalBasis.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

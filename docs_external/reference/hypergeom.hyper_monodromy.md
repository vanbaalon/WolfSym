# hypergeom.hyper_monodromy

> `hypergeom.hyper_monodromy(F, around=1, basepoint=None, basis='jets', digits=30)`  
> the monodromy matrix of a loop around 0, 1 or 'infinity' (positive orientation), in jets at the base point or in the local Frobenius basis (basis='local').

*Module:* `wolfsymb.hypergeom`

## Details

- Right action: the continued basis is basis · M; in jets M = T(loop).
- In the local basis the matrix is exp(2πiλ) on each exponent, times the unipotent log part.

## Examples

### Basic examples

```python
hyper_monodromy(F, around=1, basis='local', digits=20).matrix
```
```text
= BallMatrix(
  [[1.0 +/- 2.45e-47] + [+/- 2.45e-47]*I, [+/- 1.07e-47] + [6.28318530717958647692528676655900576839433879875 +/- 1.07e-47]*I],
  [[+/- 2.62e-47] + [+/- 2.62e-47]*I, [1.0 +/- 1.15e-47] + [+/- 1.15e-47]*I])
```

```python
G = hypergeometric2F1(rational(1, 3), rational(-2, 7), rational(5, 4), z)
hyper_monodromy(G, around=0, basis='local', digits=15).matrix
```
```text
= BallMatrix(
  [[+/- 3.31e-44] + [-1.0 +/- 3.31e-44]*I, [+/- 1.92e-44] + [+/- 1.92e-44]*I],
  [[+/- 3.23e-44] + [+/- 3.23e-44]*I, [1.0 +/- 1.87e-44] + [+/- 1.87e-44]*I])
```

### Options

```python
hyper_monodromy(F, around=1, orientation='cw', digits=15).matrix
```
```text
= BallMatrix(
  [[1.0 +/- 1.30e-40] + [6.2831853071795864769252867665590057683943 +/- 1.30e-40]*I, [+/- 1.29e-40] + [3.1415926535897932384626433832795028841972 +/- 1.29e-40]*I],
  [[+/- 4.33e-40] + [-12.566370614359172953850573533118011536789 +/- 4.33e-40]*I, [1.0 +/- 4.28e-40] + [-6.2831853071795864769252867665590057683943 +/- 4.28e-40]*I])
```

```python
hyper_monodromy(F, around=1, loop=ContinuationPath.circle(centre=1, through=rational(1, 2), turns=2), digits=15).matrix
```
```text
= BallMatrix(
  [[1.0 +/- 1.91e-37] + [-12.566370614359172953850573533118011537 +/- 1.91e-37]*I, [+/- 1.87e-37] + [-6.2831853071795864769252867665590057684 +/- 1.87e-37]*I],
  [[+/- 6.35e-37] + [25.132741228718345907701147066236023074 +/- 6.35e-37]*I, [1.0 +/- 6.24e-37] + [12.566370614359172953850573533118011537 +/- 6.24e-37]*I])
```

### Properties and relations

```python
b = rational(1, 2) + I/2
Ms = [hyper_monodromy(F, around=p, basepoint=b, digits=20).matrix for p in (0, 1, 'infinity')]
(Ms[2] @ Ms[1] @ Ms[0]).contains_identity()
```
```text
= True
```

### Scripts

```ws
hyperMonodromy(hypergeometric2F1(1, 1, 2, z), 1, 15)
```
```text
{{1.0 + -6.28318530717958647692528676655900576839433879875*I, 1.43556698295967539587626470403644046225425613678e-53 + -3.14159265358979323846264338327950288419716939938*I}, {-2.08809742975952784854729411496209521782437256258e-53 + 12.5663706143591729538505735331180115367886775975*I, 1.0 + 6.28318530717958647692528676655900576839433879875*I}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `around` |  | `1` | ``basis="jets"``: the transition matrix of the jets at the base point; ``basis="local"``: in the Frobenius basis at ``around`` (diagonal e^(2 pi i lambda) blocks times the unipotent log part). |
| `basepoint` |  | `None` | ``basepoint`` (exact; default 1/2 for 0 and 1, 2i for infinity); ``loop`` overrides the lasso ``ContinuationPath.loop(around, basepoint)``. |
| `basis` | str | `'jets'` | ``basis="jets"``: the transition matrix of the jets at the base point; ``basis="local"``: in the Frobenius basis at ``around`` (diagonal e^(2 pi i lambda) blocks times the unipotent log part). |
| `loop` |  | `None` | ``basepoint`` (exact; default 1/2 for 0 and 1, 2i for infinity); ``loop`` overrides the lasso ``ContinuationPath.loop(around, basepoint)``. |
| `digits` | int | `30` | correct significant digits of numerical results |
| `orientation` | str | `'ccw'` |  |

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

[`hypergeom.hyper_connection_matrix`](hypergeom.hyper_connection_matrix.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

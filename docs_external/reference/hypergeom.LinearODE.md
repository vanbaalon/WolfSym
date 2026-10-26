# hypergeom.LinearODE

> `hypergeom.LinearODE([p_0, p_1, ..., p_r])`  
> the operator Σ p_k(z) D^k with exact polynomial coefficients (coefficient lists or polynomials with variable=).

*Module:* `wolfsymb.hypergeom`

## Details

- `theta_form(point, sigma)`, `exponents(point)`, `local_basis(point)`, `singular_points()`.

## Examples

### Basic examples

```python
L = LinearODE([[1], [], [1]])     # y'' + y = 0
transition_matrix(L, [0, 1], digits=15)
```
```text
= BallMatrix(
  [[0.5403023058681397174009366074 +/- 5.73e-29] + [+/- 5.55e-29]*I, [0.84147098480789650665250232163 +/- 5.95e-29] + [+/- 5.55e-29]*I],
  [[-0.84147098480789650665250232163 +/- 3.18e-29] + [+/- 2.78e-29]*I, [0.54030230586813971740093660744 +/- 2.82e-29] + [+/- 2.78e-29]*I])
```

```python
LinearODE([[], [1], [0, 1]]).local_basis(0)    # z y'' + y' = 0: 1, log z
```
```text
= LocalBasis(Frobenius basis at 0: t^(0), t^(0) log^1(t)/1; t = z - 0; principal t^mu and log t (arg t in (-pi, pi]) where the basis meets the path)
```

### Options

```python
L = LinearODE([1, 0, 1 + z**2], variable=z, singular=[I, -I], name='(1 + z^2) y + y')
L, L.singular_points()
```
```text
= (LinearODE(order 2, (1 + z^2) y + y), [I, -I])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` | Expr \| None | `None` | in p_k (numbers or closed expressions), or a polynomial Expr in ``variable``. |
| `singular` |  | `None` | ``singular`` optionally lists the finite singular points exactly (they are otherwise isolated numerically, and identified with exact Gaussian rationals when p_r vanishes there). |
| `name` | str | `''` | the display name of the result |

## Related functions

[`hypergeom.transition_matrix`](hypergeom.transition_matrix.md) · [`hypergeom.LocalBasis`](hypergeom.LocalBasis.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

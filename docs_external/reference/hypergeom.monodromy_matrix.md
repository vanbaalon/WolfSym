# hypergeom.monodromy_matrix

> `hypergeom.monodromy_matrix(ode, loop, basis=None, digits=30)`  
> the monodromy of a closed path, in jets at its base point or in a local basis.

*Module:* `wolfsymb.hypergeom`

## Examples

### Basic examples

```python
L = LinearODE([[], [1], [0, 1]])
monodromy_matrix(L, ContinuationPath.circle(centre=0, through=1), basis=L.local_basis(0), digits=15)
```
```text
= BallMatrix(
  [[1.0 +/- 2.48e-50] + [+/- 2.48e-50]*I, [+/- 6.84e-50] + [6.2831853071795864769252867665590057683943387987502 +/- 6.84e-50]*I],
  [[+/- 1.58e-50] + [+/- 1.58e-50]*I, [1.0 +/- 4.46e-50] + [+/- 4.46e-50]*I])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `basis` | LocalBasis \| None | `None` |  |
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`hypergeom.connection_matrix`](hypergeom.connection_matrix.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

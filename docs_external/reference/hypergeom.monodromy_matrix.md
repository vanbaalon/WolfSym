# hypergeom.monodromy_matrix

> `hypergeom.monodromy_matrix(ode, loop, basis=None, digits=30)`  
> the monodromy of a closed path, in jets at its base point or in a local basis.

*Module:* `wolfsymb.hypergeom`

## Details

- Right action: continuing the basis around the loop gives basis · M. With a LocalBasis at the encircled point the matrix is diagonal e^(2πiλ) blocks times the unipotent logarithmic part.

## Examples

### Basic examples

```python
L = LinearODE([[], [1], [0, 1]])
monodromy_matrix(L, ContinuationPath.circle(centre=0, through=1), basis=L.local_basis(0), digits=15)
```
```text
= BallMatrix(
  [[1.0 +/- 2.49e-50] + [+/- 2.49e-50]*I, [+/- 6.84e-50] + [6.2831853071795864769252867665590057683943387987502 +/- 6.85e-50]*I],
  [[+/- 1.58e-50] + [+/- 1.58e-50]*I, [1.0 +/- 4.47e-50] + [+/- 4.47e-50]*I])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `basis` | LocalBasis \| None | `None` | a LocalBasis to express the monodromy in (None: the jets at the base point) |
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`hypergeom.connection_matrix`](hypergeom.connection_matrix.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

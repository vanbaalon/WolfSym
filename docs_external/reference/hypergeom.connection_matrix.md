# hypergeom.connection_matrix

> `hypergeom.connection_matrix(ode, path, src=None, dst=None, digits=30)`  
> Φ_dst⁻¹ T(path) Φ_src for local bases src/dst (or jets at the ends).

*Module:* `wolfsymb.hypergeom`

## Details

- Columns: the source basis elements expressed in the target basis. A LocalBasis at a regular singular point may be an end of the path (the path starts or ends at the singular point); jets are used at ordinary points.

## Examples

### Basic examples

```python
L = LinearODE([[], [1], [0, 1]])
B = L.local_basis(0)
connection_matrix(L, [0, 1], src=B, digits=15)   # (1, log z) jets at 1
```
```text
= BallMatrix(
  [1.0, 0.0],
  [0.0, 1.0])
```

```python
connection_matrix(L, [1, 0], dst=B, digits=15)   # jets at 1 in the basis (1, log z)
```
```text
= BallMatrix(
  [1.0, 0.0],
  [0.0, 1.0])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `src` | LocalBasis \| None | `None` | the LocalBasis at the start (None: the jets there) |
| `dst` | LocalBasis \| None | `None` | the LocalBasis at the end (None: the jets there) |
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`hypergeom.transition_matrix`](hypergeom.transition_matrix.md) · [`hypergeom.monodromy_matrix`](hypergeom.monodromy_matrix.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

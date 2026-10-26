# hypergeom.connection_matrix

> `hypergeom.connection_matrix(ode, path, src=None, dst=None, digits=30)`  
> Φ_dst⁻¹ T(path) Φ_src for local bases src/dst (or jets at the ends).

*Module:* `wolfsymb.hypergeom`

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
| `src` | LocalBasis \| None | `None` | Phi_dst^(-1) T(path) Phi_src: from the local basis ``src`` (or the jets at the start) to the local basis ``dst`` (or the jets at the end). |
| `dst` | LocalBasis \| None | `None` | Phi_dst^(-1) T(path) Phi_src: from the local basis ``src`` (or the jets at the start) to the local basis ``dst`` (or the jets at the end). |
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`hypergeom.transition_matrix`](hypergeom.transition_matrix.md) · [`hypergeom.monodromy_matrix`](hypergeom.monodromy_matrix.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

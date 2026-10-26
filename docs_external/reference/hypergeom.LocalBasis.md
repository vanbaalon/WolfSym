# hypergeom.LocalBasis

> `LocalBasis`  
> the canonical Frobenius basis at a regular singular point: elements t^(λ+n) log^k(t)/k! + …, coordinate t = σ(z − s) or σ/z, principal branch where the basis meets a path.

*Module:* `wolfsymb.hypergeom`

## Details

- `elements`, `groups` (exponents modulo the integers, exact), `coefficients(n)`, `radius()`, `describe()`.

## Examples

### Basic examples

```python
from wolfsymb.hypergeom.continuation import hyper_system
B = hyper_system(F).local_basis(1)
B.describe()
```
```text
= Frobenius basis at 1: t^(0), t^(0) log^1(t)/1; t = -1*(z - 1); principal t^mu and log t (arg t in (-pi, pi]) where the basis meets the path
```

```python
B.coefficients(3, 10)[1]
```
```text
= [[CBall(0.0), CBall(1.0)], [CBall(0.0), CBall(1.0)], [CBall(0.0), CBall(1.0)]]
```

## Related functions

[`hypergeom.LinearODE`](hypergeom.LinearODE.md) · [`hypergeom.connection_matrix`](hypergeom.connection_matrix.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

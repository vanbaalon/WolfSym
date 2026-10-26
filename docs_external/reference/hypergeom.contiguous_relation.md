# hypergeom.contiguous_relation

> `hypergeom.contiguous_relation(F, shifts=None)`  
> the linear relation with polynomial coefficients among r + 1 contiguous functions (default a − 1, a, a + 1), certified.

*Module:* `wolfsymb.hypergeom`

## Details

- Each shifted function is reduced to the jet basis; the relation is the kernel (signed maximal minors), cleared of denominators and content.
- `values`: parameter values for the path planning; `certify=False` skips the certificate.

## Examples

### Basic examples

```python
contiguous_relation(F)
```
```text
= ContiguousRelation((a - c) F(-1, 0, 0) + (a * z - b * z - 2 * a + c) F(0, 0, 0) + (a - a * z) F(1, 0, 0) = 0)
```

```python
contiguous_relation(F, shifts=[(0, 0, -1), (0, 0, 0), (0, 0, 1)])
```
```text
= ContiguousRelation((c^2 - c^2 * z + c * z - c) F(0, 0, -1) + (2 * c^2 * z - a * c * z - b * c * z - c^2 - c * z + c) F(0, 0, 0) + (a * c * z - a * b * z + b * c * z - c^2 * z) F(0, 0, 1) = 0)
```

### Options

```python
contiguous_relation(F, shifts=[(0, -1, 0), (0, 0, 0), (0, 1, 0)], certify=False)
```
```text
= ContiguousRelation((b - c) F(0, -1, 0) + (b * z - a * z - 2 * b + c) F(0, 0, 0) + (b - b * z) F(0, 1, 0) = 0)
```

```python
contiguous_relation(F, values={a: 1, b: 2, c: 3}).certificate
```
```text
= SeriesCertificate(proved: E(N) = 0 for N >= 1, 5 coefficients checked directly)
```

### Scripts

```ws
contiguousRelation(hypergeometric2F1(a, b, c, z))
```
```text
hypergeometric2F1(a, b, c, z) * (a * z - b * z - 2 * a + c) + hypergeometric2F1(a - 1, b, c, z) * (a - c) + hypergeometric2F1(a + 1, b, c, z) * (a - a * z)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `shifts` |  | `None` | the r + 1 shift vectors (upper then lower parameters; default for rank 2: a - 1, a, a + 1) |
| `values` |  | `None` | parameter values {symbol: number} at which the lattice path must avoid singular steps (default: the family's own numerical parameters) |
| `certify` | bool | `True` | True (default) attaches the exact series certificate of the relation; False skips it |

## Algorithms and credits

- Contiguity and the jet basis: the module Q(params)(z)<θ>/(L) with basis θ^k F; elementary operators
  (θ + a_i)F = a_i F(a + e_i), (θ + b_j − 1)F = (b_j − 1)F(b − e_j) (HGE §5.1; DLMF 16.3.1, 15.5); the opposite
  steps by inverting the step matrices off their determinant divisors. Lattice paths by A* with goals
  size / divisors / conditioning.
- Certificates: coefficient identities of the series as rational functions of the index N (all orders) plus
  the coefficients below the order bound; for direct steps also the operator identity A = Q L + R in the Ore
  algebra (wolfsymb.algebra with D = d/dz as a derivation).
- Three-term relations: DLMF 15.5.11-15.5.18 are reproduced and used as cross-checks.
- Stability: W. Gautschi, "Computational aspects of three-term recurrence relations", SIAM Rev. 9 (1967) 24-82;
  F. W. J. Olver, "Numerical solution of second-order linear difference equations", J. Res. NBS 71B (1967)
  111-129; J. C. P. Miller's backward recurrence; Poincaré-Perron characteristic roots.

## Related functions

[`hypergeom.hyper_shift_reduce`](hypergeom.hyper_shift_reduce.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)

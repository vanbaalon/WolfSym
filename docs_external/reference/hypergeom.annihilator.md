# hypergeom.annihilator

> `hypergeom.annihilator(F, variable=None)`  
> the θ-operator L (θ = z d/dz) with L F = 0: θ ∏(θ + b_j − 1) − z ∏(θ + a_i) for pFq.

*Module:* `wolfsymb.hypergeom`

## Details

- Returns a `ThetaOperator`: Ore products (`*`), left division (`divmod`, `rem`), `apply(expr)` through diff, `apply_series`, `to_d()` (D = d/dz form), `to_algebra()` (an element of the Ore algebra), `annihilates(F)` (an exact certificate).
- A user family with Q(−1) ≠ 0 gets θ (Q(θ − 1) − X P(θ)); an argument X = κ z^m uses θ_X = θ_z/m, any other argument the chain rule.

## Examples

### Basic examples

```python
annihilator(F)
```
```text
= theta^2 * (1 - z) - a * b * z + theta * (c - a * z - b * z - 1)
```

```python
annihilator(F).annihilates(F)
```
```text
= SeriesCertificate(proved: E(N) = 0 for N >= 1, 5 coefficients checked directly)
```

### Scope

```python
annihilator(hypergeometric1F1(a, b, z))
```
```text
= theta^2 - a * z + theta * (b - z - 1)
```

```python
annihilator(hyper_family([a], [b], z**2), variable=z)
```
```text
= theta^2 / 4 - a * z^2 + theta * (b / 2 - z^2 / 2 - 1/2)
```

```python
annihilator(hyper_family([1, 1], [2], z)).apply(-log(1 - z)/z)
```
```text
= 0
```

### Scripts

```ws
annihilator(hypergeometric2F1(a, b, c, z))
```
```text
theta^2 * (1 - z) - a * b * z + theta * (c - a * z - b * z - 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` |  | `None` | the variable of theta = variable d/dvariable when the argument is not z itself (default: the family's variable) |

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

[`hypergeom.hyper_family`](hypergeom.hyper_family.md) · [`algebra`](algebra.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)

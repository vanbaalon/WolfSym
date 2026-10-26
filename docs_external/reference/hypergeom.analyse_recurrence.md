# hypergeom.analyse_recurrence

> `hypergeom.analyse_recurrence(rec)`  
> the Poincaré-Perron characteristic data: y(n+1)/y(n) ~ t n^κ (1 + μ/n) per solution class, and which class is minimal.

*Module:* `wolfsymb.hypergeom`

## Details

- `decided` is False when both classes grow alike to second order; then no minimal solution is claimed.

## Examples

### Basic examples

```python
rec = hyper_shift_recurrence(F, (0, 0, 1))
analyse_recurrence(rec, values={a: Fraction(1, 3), b: Fraction(1, 2), c: Fraction(3, 4), z: Fraction(1, 10)})
```
```text
= RecurrenceAnalysis(roots=[(mpf('-9.0'), mpf('0.0'), mpf('-0.16666666666666666')), (mpf('1.0'), mpf('0.0'), mpf('0.0'))], minimal=1, decided=True, note='distinct moduli |t|')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `values` |  | `None` | Characteristic roots of A y(n+1) + B y(n) + C y(n-1) = 0 as n -> +oo (coefficients polynomial in n after clearing denominators; numerical after ``values``). |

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

[`hypergeom.propagate_recurrence`](hypergeom.propagate_recurrence.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)

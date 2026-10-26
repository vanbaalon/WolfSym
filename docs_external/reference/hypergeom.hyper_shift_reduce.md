# hypergeom.hyper_shift_reduce

> `hypergeom.hyper_shift_reduce(F, shift)`  
> F(params + shift) = Σ r_k θ^k F with rational coefficients r_k, the lattice path, its singular divisor and an exact certificate.
>
> `hypergeom.hyper_shift_reduce(F, shift, basis=[s1, s2])`  
> the same in the basis of two shifted functions.

*Module:* `wolfsymb.hypergeom`

## Details

- `shift`: a vector (upper then lower parameters), a dict {parameter: k} (declared parameters of a user family too) or the target family.
- `divisor`: the parameter loci where a step on the path is singular; `result_divisor`: the poles of the coefficients. At numerical parameters (or `values`) the path avoids singular steps, with bypasses (`pad`); none available raises SingularShiftOperator.
- `certificate` proves D(z) F' = Σ N_k θ^k F coefficientwise for all orders; `operator_certificate` (direct steps) checks A = Q L + R in the Ore algebra.
- `goal`: "size", "divisors" or "conditioning" (needs `z`); `.expr()` with the heads, `.evaluate(values, z)`, `.check_numeric(values, z)`.

## Examples

### Basic examples

```python
hyper_shift_reduce(F, (1, 0, 0)).coefficients
```
```text
= [1, 1 / a]
```

```python
hyper_shift_reduce(F, (-1, 0, 0))
```
```text
= ShiftReduction(2F1([a - 1, b]; [c]; z) = [(b * z + a - c) / (a - c), (z - 1) / (a - c)] . ['F', 'θF']; 1 steps, divisor ['a - c = 0'])
```

```python
r = hyper_shift_reduce(F, (2, -1, 3), certify=True)
r.certificate, [str(d) for d in r.divisor][:4]
```
```text
= (SeriesCertificate(proved: E(N) = 0 for N >= 4, 8 coefficients checked directly), ['a = 0', 'a + 1 = 0', 'b - c = 0', 'a - c + 2 = 0'])
```

### Options

```python
hyper_shift_reduce(F, (2, 0, 0), basis=[(0, 0, 0), (1, 0, 0)]).coefficients
```
```text
= [(a - c + 1) / (a * z - a + z - 1), (a * z - b * z - 2 * a + c + z - 2) / (a * z - a + z - 1)]
```

```python
G = hyper_family([Fraction(1, 3), Fraction(2, 7)], [Fraction(4, 3)], z)
len(hyper_shift_reduce(G, (0, 0, 4), goal='conditioning', z=Fraction(1, 10), pad=1).path)
```
```text
= 4
```

```python
hyper_shift_reduce(F, (0, 0, 1), values={a: 1, b: 2, c: 3}, avoid=[a - c + 5]).path
```
```text
= [ShiftStep(raise_lower[0] at (0, 0, 0))]
```

```python
hyper_shift_reduce(G, (5, -5, 5), certify=False).check_numeric(None, Fraction(1, 5))
```
```text
= 0.0
```

### Applications

2F1(1/3, -7/3; -1/4; 1/3) outside the Euler strip, from the anchor b = 2/3, c = 7/4


```python
A = hyper_family([Fraction(1, 3), Fraction(2, 3)], [Fraction(7, 4)], Fraction(1, 3))
hyper_shift_reduce(A, (0, -3, -2)).expr()
```
```text
= 14017 * hypergeometric2F1(1/3, 2/3, 7/4, 1/3) / 9477 + 42176 * hypergeometric2F1(4/3, 5/3, 11/4, 1/3) / 597051
```

### Possible issues

b = c: the family has rank 1, F(c + 1) is not in the span of F and θF


```python
try:
    hyper_shift_reduce(hyper_family([Fraction(1, 3), Fraction(2, 3)], [Fraction(2, 3)], z), (0, 0, 1))
except Exception as e:
    print(type(e).__name__)
```
```text
SingularShiftOperator
```

### Scripts

```ws
hyperShiftReduce(hypergeometric2F1(a, b, c, z), {1, 0, 0})
```
```text
b * z * hypergeometric2F1(a + 1, b + 1, c + 1, z) / c + hypergeometric2F1(a, b, c, z)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `basis` |  | `'jet'` | 'jet' (default): the basis F, theta F, ...; or a list of r shift vectors: the result in those r shifted functions |
| `goal` | str | `'size'` | 'size' (default: fewest steps, direct steps first), 'divisors' (also no step singular at `values` or on an `avoid` divisor) or 'conditioning' (least summed log10 condition number of the step matrices at numerical parameters and `z`) |
| `values` |  | `None` | parameter values {symbol: number} at which the lattice path must avoid singular steps (default: the family's own numerical parameters) |
| `avoid` |  | `'()'` | extra divisors (expressions e, meaning e = 0) on which no step of the path may be singular |
| `z` |  | `None` | a numerical argument for goal='conditioning' |
| `certify` | bool | `True` | True (default) attaches the exact series certificate (and the Ore-algebra operator certificate for direct steps); False skips it |
| `pad` | int | `2` | how many lattice steps beyond the box spanned by the target the path search may go (default 2) |

## Errors

- `E_SINGULAR_SHIFT`: every lattice path in the search box crosses a singular contiguity step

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

[`hypergeom.contiguous_relation`](hypergeom.contiguous_relation.md) · [`hypergeom.hyper_shift_recurrence`](hypergeom.hyper_shift_recurrence.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)

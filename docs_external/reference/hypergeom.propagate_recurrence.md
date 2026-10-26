# hypergeom.propagate_recurrence

> `hypergeom.propagate_recurrence(rec, anchors, target)`  
> y(target) from anchor values in the stable direction: forward for dominant or neutral solutions (precision raised by the estimated loss), Olver's backward algorithm (checked by Miller) for the minimal solution.

*Module:* `wolfsymb.hypergeom`

## Details

- `solution`: "auto" decides from the anchors, "minimal" needs one anchor, "dominant".
- The result carries `method`, `condition` (forward amplification), `digits_lost`, `crosscheck` and `explain()`.
- Raises InsufficientBoundaryData (one anchor, solution not minimal) and NoStableRecurrence (forward loss above `max_loss` and no decided minimal solution).

## Examples

### Basic examples

```python
G = hyper_family([Fraction(1, 3), Fraction(1, 2)], [Fraction(3, 4)], z)
rec = hyper_shift_recurrence(G, (0, 0, 1))
mpmath.mp.dps = 50
y0 = mpmath.hyp2f1(mpmath.mpf(1)/3, 0.5, 0.75, 0.1); y1 = mpmath.hyp2f1(mpmath.mpf(1)/3, 0.5, 1.75, 0.1)
r = propagate_recurrence(rec, {0: y0, 1: y1}, 120, values={z: Fraction(1, 10)}, digits=40)
r.method, mpmath.nstr(r.value, 20)
```
```text
= ('forward', '8.5358435212778027463e+94')
```

### Options

```python
r = propagate_recurrence(rec, {0: y0}, 60, values={z: Fraction(1, 10)}, solution='minimal', digits=30, max_loss=10, nmax=5000)
r.method
```
```text
= olver
```

### Possible issues

```python
try:
    propagate_recurrence(rec, {0: y0}, 10, values={z: Fraction(1, 10)})
except Exception as e:
    print(type(e).__name__)
```
```text
InsufficientBoundaryData
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `values` |  | `None` |  |
| `digits` | int | `30` | y(target) for y(n) solving A y(n+1) + B y(n) + C y(n-1) = 0 from anchor values (a dict {n: value}, mpmath numbers or exact numbers) at ``digits`` digits, in a numerically stable way. ``solution``: "auto" (decide from the anchors: minimal when their ratio agrees with the minimal solution's to the anchors' precision), "minimal" (one anchor suffices), "dominant". |
| `solution` | str | `'auto'` | ``solution``: "auto" (decide from the anchors: minimal when their ratio agrees with the minimal solution's to the anchors' precision), "minimal" (one anchor suffices), "dominant". |
| `max_loss` | float \| None | `None` | Forward recurrence is used when its estimated loss stays below ``max_loss`` digits (default digits/2) after the working precision is raised by that loss; otherwise the minimal solution is computed backward (Olver, checked by Miller). |
| `nmax` | int | `100000` |  |

## Errors

- `E_BOUNDARY_DATA`: one anchor for a solution that is not declared minimal
- `E_NO_STABLE_RECURRENCE`: forward recurrence too lossy and no minimal solution decided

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

[`hypergeom.hyper_shift_evaluate`](hypergeom.hyper_shift_evaluate.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)

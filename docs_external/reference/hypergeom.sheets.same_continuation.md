# hypergeom.sheets.same_continuation

> `same_continuation(H, path1, path2, digits=30, values=None)`  
> do two exact polygons with common endpoints continue the whole solution space of the Appell F1 system in the same way? A SheetDecision (verdict, reason, homotopic, loop, digits).

*Module:* `wolfsymb.hypergeom.sheets`

## Details

- "same" iff the paths are homotopic (exact); "different" when the certified transport matrices T(path1), T(path2) have disjoint balls in some entry; otherwise "undecided" (non-homotopic, monodromy of the loop trivial to the working precision).

## Examples

### Basic examples

```python
lp = multi_loop(b, 1, R(1, 2), radius=R(1, 8))   # y around x
same_continuation(H, lp, [b], digits=20)
```
```text
= SheetDecision(different: the certified transport matrices differ in entry (0, 0))
```

```python
same_continuation(H, multi_loop(b, 0, 1, radius=R(1, 4)), multi_loop(b, 0, 1, radius=R(1, 3), vertices=8), digits=20)
```
```text
= SheetDecision(same: homotopic paths (exact braid-group decision): equal transport matrices)
```

### Scope

```python
# c - a - b1 = 1/2: twice around x = 1 is the identity matrix, but not homotopic
H2 = appell_f1(R(1, 8), R(1, 8), R(2, 7), R(3, 4))
one = multi_loop(b, 0, 1, radius=R(1, 4))
same_continuation(H2, one + one[1:], [b], digits=20)
```
```text
= SheetDecision(undecided: not homotopic (loop x1^2) but the transport matrices agree to 20 digits (the monodromy of the loop may be trivial))
```

### Options

```python
F = appell_f1()
vals = {'a': R(1, 3), 'b1': R(1, 2), 'b2': R(2, 7), 'c': R(5, 4)}
same_continuation(F, multi_loop(b, 0, 1, radius=R(1, 4)), [b], digits=15, values=vals).verdict
```
```text
= different
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |
| `values` |  | `None` | parameter values {name or symbol: number} that override those stored in H (symbolic parameters must get values for the numerics) |

## Errors

- `E_UNSUPPORTED_DOMAIN`: a path through the singular locus, symbolic parameters, a malformed point
- `E_BRANCH_REQUIRED`: the radial path to the target meets the singular locus (a cut): give a path
- `E_NO_CERTIFIED_METHOD`: a point on a singular component not through the origin, or ratios outside the Pochhammer form of the certified tail bound
- `E_PARAMETER_POLE`: a lower parameter at a non-positive integer
- `E_RESONANCE`: a parameter point where the generic Pfaffian matrices are infinite and the rank changes

## Related functions

[`hypergeom.sheets.compare_germs`](hypergeom.sheets.compare_germs.md) · [`hypergeom.multi_monodromy`](hypergeom.multi_monodromy.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)

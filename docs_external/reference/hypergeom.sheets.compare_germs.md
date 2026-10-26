# hypergeom.sheets.compare_germs

> `compare_germs(g1, g2)`  
> decide whether two germs of F1 at the same point are the same germ (also ``g1.same_sheet(g2)``): a SheetDecision.

*Module:* `wolfsymb.hypergeom.sheets`

## Details

- "same": the paths differ by a loop in the local group of the origin (homotopic paths included): certified without numerics. "different": the certified germ vectors Y = (θ^s F) are disjoint balls in some entry. "undecided": non-homotopic paths whose germs agree to the working precision (the monodromy may fix this germ, e.g. finite monodromy at rational parameters).
- Outside the F1 arrangement only the numerical comparison is available (never "same").

## Examples

### Basic examples

```python
up = multi_continue(H, [b, ((1, R(1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], digits=20)
down = multi_continue(H, [b, ((1, R(-1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], digits=20)
compare_germs(up, down)
```
```text
= SheetDecision(different: the certified germ vectors differ in entry 0 (theta^(0, 0) F): [1.24190062899153644665553414924168844403346714 +/- 9.09e-45] + [0.44108676879766275479841788528318593553156646 +/- 9.09e-45]*I vs [1.24190062899153644665553414924168844403346714 +/- 9.09e-45] + [-0.44108676879766275479841788528318593553156646 +/- 9.09e-45]*I)
```

```python
# a loop of y around x = y near the origin does not change F
p = (R(1, 4), R(1, 8))
g0 = multi_germ(H, p, digits=20)
g1 = multi_continue(g0, multi_loop(p, 1, R(1, 4), radius=R(1, 16)), digits=20)
compare_germs(g1, g0)
```
```text
= SheetDecision(same: the paths differ by the loop yx, which lies in the local group of the origin where F1 is analytic (certified, no numerics))
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: a path through the singular locus, symbolic parameters, a malformed point
- `E_BRANCH_REQUIRED`: the radial path to the target meets the singular locus (a cut): give a path
- `E_NO_CERTIFIED_METHOD`: a point on a singular component not through the origin, or ratios outside the Pochhammer form of the certified tail bound
- `E_PARAMETER_POLE`: a lower parameter at a non-positive integer
- `E_RESONANCE`: a parameter point where the generic Pfaffian matrices are infinite and the rank changes

## Related functions

[`hypergeom.multi_continue`](hypergeom.multi_continue.md) · [`hypergeom.sheets.same_continuation`](hypergeom.sheets.same_continuation.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)

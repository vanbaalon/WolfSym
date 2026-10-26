# hypergeom.sheets.loop_class

> `loop_class(loop)`  
> the homotopy class (PathClass) of a closed exact polygon in the complement of the Appell F1 arrangement, conjugated to the base point b* = (i/8, 1/16 + i/4).

*Module:* `wolfsymb.hypergeom.sheets`

## Details

- The complement of x y (x − 1)(y − 1)(x − y) = 0 is M_{0,5}; a path is a pure braid of the points 0, 1, x, y. The braid word comes from an exact generic projection (crossing times are rationals on every segment); two loops are homotopic iff Artin's action on F_4 agrees (Artin's representation is faithful): an exact decision.
- The class prints as the combed word l = l_y . l_x of π1 = F_3 ⋊ F_2: l_x in x1, x0 (x around 1, 0), l_y in y1, y0, yx (y around 1, 0, x). The generators are the straight counter-clockwise lassos from b*.
- Loops at other base points are joined to b* by a canonical connector; a path through the locus raises UnsupportedDomainError.

## Examples

### Basic examples

```python
loop_class(multi_loop(b, 0, 1, radius=R(1, 4)))
```
```text
= x1
```

```python
X1, Y1 = multi_loop(b, 0, 1, radius=R(1, 4)), multi_loop(b, 1, 1, radius=R(1, 4))
loop_class(X1 + Y1[1:])
```
```text
= y1^-1*yx^-1*y1*yx*y1 . x1
```

### Scope

```python
# a commutator: abelian winding 0, but not null-homotopic
X1, Y1 = multi_loop(b, 0, 1, radius=R(1, 4)), multi_loop(b, 1, 1, radius=R(1, 4))
c = loop_class(X1 + Y1[1:] + X1[::-1][1:] + Y1[::-1][1:])
c, c.trivial
```
```text
= (PathClass(y1^-1*yx^-1*y1*yx), False)
```

```python
# homotopic polygons have equal classes
loop_class(multi_loop(b, 0, 1, radius=R(1, 4))) == loop_class(multi_loop(b, 0, 1, radius=R(1, 3), vertices=5))
```
```text
= True
```

### Possible issues

```python
# raises: the segment passes through x = 1
loop_class([(R(1, 2), R(1, 4)), (R(3, 2), R(1, 4)), (R(1, 2), R(1, 4))])
```
```text
! UnsupportedDomainError: the path meets the F1 singular locus (two of the points 0, 1, x, y coincide)
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: a path through the singular locus, symbolic parameters, a malformed point
- `E_BRANCH_REQUIRED`: the radial path to the target meets the singular locus (a cut): give a path
- `E_NO_CERTIFIED_METHOD`: a point on a singular component not through the origin, or ratios outside the Pochhammer form of the certified tail bound
- `E_PARAMETER_POLE`: a lower parameter at a non-positive integer
- `E_RESONANCE`: a parameter point where the generic Pfaffian matrices are infinite and the rank changes

## Related functions

[`hypergeom.sheets.same_continuation`](hypergeom.sheets.same_continuation.md) · [`hypergeom.multi_monodromy`](hypergeom.multi_monodromy.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)

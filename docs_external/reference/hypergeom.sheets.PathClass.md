# hypergeom.sheets.PathClass

> `PathClass`  
> the class of a loop at b*: ``images`` (Artin automorphism, the exact invariant compared by ==), ``fiber``/``base`` words, ``text``, ``trivial``, ``local``, ``braid``.

*Module:* `wolfsymb.hypergeom.sheets`

## Details

- ``trivial``: null-homotopic, so the continuation of the whole solution space is the identity.
- ``local``: the loop lies in the local fundamental group of the origin (loops of x and y near 0: around x = 0, y = 0, x = y), decided as the stabilizer of the curve around the cluster {0, x, y}; F1 is analytic there, so such a loop does not change F (it may change the other solutions).

## Examples

### Basic examples

```python
c = loop_class(multi_loop(BASE_POINT, 1, 0, radius=R(1, 32)))
c.text, c.trivial, c.local
```
```text
= ('y0', False, True)
```

## Related functions

[`hypergeom.sheets.loop_class`](hypergeom.sheets.loop_class.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)

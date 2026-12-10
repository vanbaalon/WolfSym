# nullSpaceMod

> `nullSpaceMod(m, p)`  
> a basis of the right null space of m over GF(p), as rows.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `NullSpace[m, Modulus -> p]`. One vector per free column of the reduced row echelon form, with 1 in that column; the last free column comes first (Mathematica's order). Entries are in 0 .. p - 1.

## Examples

### Basic examples

```ws
nullSpaceMod({{1, 2, 3}}, 7)
nullSpaceMod({{1, 2}, {2, 4}}, 7)
```
```text
{{4, 0, 1}, {5, 1, 0}}
{{5, 1}}
```

## Related functions

[`matrixRankMod`](matrixRankMod.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

# rowReduceMod

> `rowReduceMod(m, p)`  
> the reduced row echelon form of m over GF(p).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `RowReduce[m, Modulus -> p]`; entries in 0 .. p - 1.

## Examples

### Basic examples

```ws
rowReduceMod({{2, 4, 1}, {1, 2, 5}}, 7)
```
```text
{{1, 2, 0}, {0, 0, 1}}
```

## Related functions

[`matrixRankMod`](matrixRankMod.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

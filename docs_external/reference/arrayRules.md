# arrayRules

> `arrayRules(a)`  
> the rules {i, j, ...} -> value of the non-zero entries, then {_, _, ...} -> 0.
>
> `arrayRules(a, d)`  
> the entries different from d.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ArrayRules[array]` for nested lists and SparseArray; positions are 1-based, in row-major order.

## Examples

### Basic examples

```ws
arrayRules({{0, 2}, {3, 0}})
arrayRules(sparseArray({{1, 2} -> 3}, {2, 2}))
```
```text
{{1, 2} -> 2, {2, 1} -> 3, {_, _} -> 0}
{{1, 2} -> 3, {_, _} -> 0}
```

## Related functions

[`matrixRankMod`](matrixRankMod.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

# arrayDepth

> `arrayDepth(t)`  
> the number of levels of the full rectangular array t (0 for a non-list).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ArrayDepth[expr]` for nested lists.

## Examples

### Basic examples

```ws
arrayDepth({{1, 2}, {3, 4}})
arrayDepth(constantArray(0, {2, 2, 2}))
arrayDepth({{1}, 2})
```
```text
2
3
1
```

## Related functions

[`arrayQ`](arrayQ.md) · [`dimensions`](dimensions.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

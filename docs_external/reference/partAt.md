# partAt

> `partAt(l, {i, j, ...})`  
> the part l[[i, j, ...]] with the indices given as a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `l[[Sequence @@ idx]]` (the converter writes partAt).

## Examples

### Basic examples

```ws
partAt({{1, 2}, {3, 4}}, {2, 1})
```
```text
3
```

## Related functions

[`part`](part.md) · [`extract`](extract.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

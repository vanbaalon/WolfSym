# at

> `v[i]`  
> element i of a list (indices from 0).
>
> `A[i, j]`  
> element (i, j) of a nested list.

*Module:* `wolfsymb.script`

## Details

- Mathematica's `v[[i]]` counts from 1; scripts count from 0 in `v[i]`. The function forms `part(...)` and `setPart(...)` count from 1. A repeated index name is summed (Einstein summation, see `indexRange`).

## Examples

### Basic examples

```ws
v := {10, 20, 30}
v[0]
v[2]
A := {{1, 2}, {3, 4}}
A[1, 0]
```
```text
10
30
3
```

### Part versus index

```ws
v := {10, 20, 30}
part(v, 1)
v[0]
```
```text
10
10
```

## Related functions

[`setPart`](setPart.md) · [`indexRange`](indexRange.md)

## Guides

[Scripts: the language](guide-script-language.md)

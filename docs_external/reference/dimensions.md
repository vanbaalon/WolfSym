# dimensions

> `dimensions(list)`  
> the list {n1, n2, ...} of the sizes of a nested list along each level.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Dimensions[list]`. The dimensions follow the first elements while the sublists at a level have equal length; for a ragged list it stops at the ragged level (`dimensions({{1, 2}, {3}})` is `{2}`). An atom has dimensions `{}`, the empty list `{0}`.

## Examples

### Basic examples

```ws
dimensions({{1, 2, 3}, {4, 5, 6}})
dimensions({1, 2, 3})
```
```text
{2, 3}
{3}
```

### Scope

```ws
dimensions({{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}})
dimensions({{1, 2}, {3}})
dimensions({})
dimensions(5)
```
```text
{2, 2, 2}
{2}
{0}
{}
```

### Properties and relations

```ws
dimensions(identity(3))
dimensions(array((i, j) |-> i j, {2, 4}))
```
```text
{3, 3}
{2, 4}
```

## Related functions

[`length`](length.md) · [`array`](array.md) · [`constantArray`](constantArray.md) · [`identity`](identity.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

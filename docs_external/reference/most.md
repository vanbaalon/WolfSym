# most

> `most(list)`  
> list without its last element.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Most[list]`. The result for the empty list is `{}`; sums and products are read as lists of terms or factors.

## Examples

### Basic examples

```ws
most({1, 2, 3})
most({1})
```
```text
{1, 2}
{}
```

### Scope

```ws
most({})
most(a + b + c)
```
```text
{}
{a, b}
```

### Properties and relations

```ws
most({1, 2, 3}) = drop({1, 2, 3}, -1)
append(most({1, 2, 3}), 3)
```
```text
[1, 2] = [1, 2]
{1, 2, 3}
```

## Related functions

[`rest`](rest.md) · [`last`](last.md) · [`drop`](drop.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

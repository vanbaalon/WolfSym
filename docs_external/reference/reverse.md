# reverse

> `reverse(list)`  
> list in reverse order.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Reverse[list]`, top level. A sum or product gives the list of its terms in reverse canonical order (`reverse(a + b)` is `{b, a}`).

## Examples

### Basic examples

```ws
reverse({1, 2, 3})
```
```text
{3, 2, 1}
```

### Scope

```ws
reverse(a + b)
reverse({})
```
```text
{b, a}
{}
```

### Properties and relations

```ws
reverse(reverse({1, 2, 3}))
first(reverse({a, b, c})) = last({a, b, c})
```
```text
{1, 2, 3}
c = c
```

## Related functions

[`sort`](sort.md) · [`first`](first.md) · [`last`](last.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

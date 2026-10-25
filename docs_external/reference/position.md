# position

> `position(list, x)`  
> the list of the positions {{k}, ...} of the elements of list equal to x.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Position[list, pattern]`. Differences: only the top level of the list is searched (`position({{1, 2}, {3, 1}}, 1)` is `{}`), x is compared by equality instead of being a pattern, and each position is a one-element list `{k}`. Positions are 1-based; a missing x gives `{}`.

## Examples

### Basic examples

```ws
position({a, b, a, c, a}, a)
```
```text
{{1}, {3}, {5}}
```

### Scope

```ws
position({f(a), g(b)}, f(a))
position({1, 2}, 9)
position({{1, 2}, {3, 1}}, 1)
```
```text
{{1}}
{}
{}
```

### Properties and relations

```ws
L := {a, b, a, c}
map(p |-> part(L, first(p)), position(L, a))
```
```text
{a, a}
```

## Related functions

[`count`](count.md) · [`memberQ`](memberQ.md) · [`part`](part.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

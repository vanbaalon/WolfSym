# lhs

> `lhs(eq)`  
> the left-hand side of an equation or rule; any other expression is returned unchanged.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `lhs[eq]` (the `Equal`/`Rule` first argument). Works on equations `a = b` and on rules `x -> v`. Anything else is returned as is (`lhs(5)` is 5).

## Examples

### Basic examples

```ws
lhs(x + 1 = 2)
lhs(x -> 3)
```
```text
x + 1
x
```

### Scope

```ws
e := (u = v + 1)
lhs(e)
lhs(5)
```
```text
u
5
```

### Properties and relations

```ws
e := (u = v + 1)
lhs(e) - rhs(e)
map(lhs, {a -> 1, b -> 2})
```
```text
u - v - 1
{a, b}
```

## Related functions

[`rhs`](rhs.md) · [`part`](part.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

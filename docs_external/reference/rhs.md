# rhs

> `rhs(eq)`  
> the right-hand side of an equation or rule; any other expression is returned unchanged.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `rhs[eq]` (the second argument of `Equal` or `Rule`). Works on equations `a = b` and on rules `x -> v`; anything else is returned as is (`rhs({1})` is `{1}`).

## Examples

### Basic examples

```ws
rhs(x + 1 = 2)
rhs(x -> 3)
```
```text
2
3
```

### Scope

```ws
rhs({1})
map(rhs, {a -> 1, b -> 2})
```
```text
{1}
{1, 2}
```

### Properties and relations

```ws
e := (u = v + 1)
rhs(e)
lhs(e) = rhs(e)
```
```text
v + 1
u = v + 1
```

## Related functions

[`lhs`](lhs.md) · [`part`](part.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

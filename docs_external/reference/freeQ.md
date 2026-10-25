# freeQ

> `freeQ(expr, p)`  
> true when no part of expr, at any level, matches p (a symbol, a value or a pattern).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `FreeQ[expr, p]`. Every level of expr is searched (`freeQ({a, {b}}, b)` is false), and p may be a pattern as for `cases`: `freeQ(f(1, g(2)), g(?_))` is false.
- Function heads count, as in Mathematica: `freeQ(f(x, y), f)` is false.

## Examples

### Basic examples

```ws
freeQ(x^2 + y, z)
freeQ(x^2 + y, y)
```
```text
true
false
```

### Scope

```ws
freeQ({1, 2, 3}, 4)
freeQ({a, {b}}, b)
freeQ(f(x, y), y)
freeQ(f(1, g(2)), g(?_))
```
```text
true
false
false
false
```

### Properties and relations

```ws
freeQ({1, 2, 3}, 2) = not(memberQ({1, 2, 3}, 2))
```
```text
False = False
```

## Related functions

[`memberQ`](memberQ.md) · [`matchQ`](matchQ.md) · [`headQ`](headQ.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

# freeQ

> `freeQ(expr, x)`  
> true when the symbol x does not occur in the expression expr.
>
> `freeQ(list, x)`  
> for a list, true when x is not one of its elements.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `FreeQ[expr, x]`. For an expression the test is on the free symbols of expr, so x should be a symbol: `freeQ(x^2 + y, z)` is true and `freeQ(1/x, x)` false, while a head is not a symbol of the expression (`freeQ(f(x, y), f)` is true).
- Difference: for a list argument only its top-level elements are examined, like `memberQ` negated (`freeQ({a, {b}}, b)` is true).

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
```
```text
true
true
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

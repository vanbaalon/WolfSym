# if

> `if(c, a, b)`  
> a when the condition c is true, b when false.
>
> `if(c, a)`  
> a when true, nothing (void) otherwise.

*Module:* `wolfsymb.script`

## Details

- Only the chosen branch is evaluated. The condition is decided by simplification; `if(2 = 2, ...)` treats an equation as the question whether both sides are equal.
- Mathematica keeps `If[c, a, b]` unevaluated when c is undecided; here the result is `piecewise(a, c, b)`. With no else branch an undecided condition is an error.

## Examples

### Basic examples

```ws
if(1 < 2, a, b)
if(2 = 2, yes, no)
if(2 < 1, a)
```
```text
a
yes
```

### Symbolic conditions

```ws
if(x > 0, 1, 2)
fib(n) := if(n < 2, n, fib(n - 1) + fib(n - 2))
fib(10)
```
```text
piecewise(1, 0 < x, 2)
55
```

## Related functions

[`cond`](cond.md) · [`while`](while.md) · [`piecewise`](piecewise.md)

## Guides

[Scripts: the language](guide-script-language.md)

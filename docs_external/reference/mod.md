# mod

> `mod(a, b)`  
> a modulo b for integers or rationals, with the sign of b (floor convention).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Mod[a, b]`. Same floor convention: `mod(-7, 5)` is 3 and `mod(7, -5)` is -3; `quotient(a, b)` is the matching floor quotient, so a = b quotient(a, b) + mod(a, b).
- Rationals work (`mod(7/2, 2)` is 3/2); symbolic arguments stay an unevaluated call, `mod(x, 2)`. `mod(a, 0)` is an error (ZeroDivisionError).

## Examples

### Basic examples

```ws
mod(17, 5)
mod(-7, 5)
```
```text
2
3
```

### Scope

```ws
mod(7, -5)
5 quotient(-7, 5) + mod(-7, 5) = -7
mod(7/2, 2)
mod(x, 2)
```
```text
-3
-7 = -7
3/2
mod(x, 2)
```

## Related functions

[`quotient`](quotient.md) · [`gcd`](gcd.md) · [`evenQ`](evenQ.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

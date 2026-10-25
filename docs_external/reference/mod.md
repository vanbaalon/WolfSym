# mod

> `mod(a, b)`  
> a modulo b for integers, with the sign of b (floor convention).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Mod[a, b]`. Same floor convention: `mod(-7, 5)` is 3 and `mod(7, -5)` is -3; `quotient(a, b)` is the matching floor quotient, so a = b quotient(a, b) + mod(a, b).
- Only explicit integers; `mod(a, 0)` is an error (ZeroDivisionError).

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
```
```text
-3
-7 = -7
```

## Related functions

[`quotient`](quotient.md) · [`gcd`](gcd.md) · [`evenQ`](evenQ.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

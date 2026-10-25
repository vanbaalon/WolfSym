# factorial

> `factorial(n)`  
> n! for a non-negative integer n.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Factorial[n]` or `n!`. Only explicit non-negative integers are accepted: a symbol or a negative number is an error (use `gamma(n + 1)` for symbolic arguments).
- The result is an exact big integer.

## Examples

### Basic examples

```ws
factorial(5)
factorial(20)
```
```text
120
2432902008176640000
```

### Scope

```ws
f(0) := 1
f(n) := n f(n - 1)
f(6) = factorial(6)
```
```text
720 = 720
```

## Related functions

[`binomial`](binomial.md) · [`pochhammer`](pochhammer.md) · [`gamma`](gamma.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

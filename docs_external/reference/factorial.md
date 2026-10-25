# factorial

> `factorial(n)`  
> n! for a non-negative integer n; Gamma(n + 1) for a rational n.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Factorial[n]` or `n!`. A non-negative integer gives an exact big integer. A half-integer gives a closed form (`factorial(1/2)` is sqrt(pi)/2), another rational the unevaluated Gamma(x + 1). A symbolic n stays `factorial(n)`; a negative integer is an error (a pole of Gamma).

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
factorial(1/2)
factorial(-1/2)
factorial(1/3)
factorial(n)
```
```text
720 = 720
sqrt(pi) / 2
sqrt(pi)
Gamma(4/3)
factorial(n)
```

## Related functions

[`binomial`](binomial.md) · [`pochhammer`](pochhammer.md) · [`gamma`](gamma.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

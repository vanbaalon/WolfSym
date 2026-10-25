# binomial

> `binomial(n, k)`  
> the binomial coefficient n choose k (n any expression, k a non-negative integer).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Binomial[n, k]`.
- With integer n and k the result is exact (zero when k > n). A symbolic n gives the falling-factorial polynomial n (n - 1) ... (n - k + 1) / k!, so k must be an explicit integer.
- Negative or non-integer n together with a numeric k is not supported (an error), unlike Mathematica's extension to all complex arguments.

## Examples

### Basic examples

```ws
binomial(5, 2)
binomial(5, 7)
```
```text
10
0
```

### Scope

```ws
binomial(n, 3)
expand(binomial(n, 2))
```
```text
n * (n - 2) * (n - 1) / 6
n^2 / 2 - n / 2
```

## Related functions

[`factorial`](factorial.md) · [`pochhammer`](pochhammer.md) · [`expand`](expand.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

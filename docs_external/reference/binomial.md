# binomial

> `binomial(n, k)`  
> the binomial coefficient n choose k (n any expression; k an integer, or symbolic and left unevaluated).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Binomial[n, k]`.
- With integer n and k the result is exact (zero when k > n). A symbolic n and an integer k give the falling-factorial polynomial n (n - 1) ... (n - k + 1) / k!. Negative and rational n work through that polynomial (`binomial(-3, 2)` is 6, `binomial(1/2, 2)` is -1/8), and a negative integer k follows Mathematica's convention (`binomial(-3, -5)` is 6). A symbolic k stays unevaluated: `binomial(n, k)`.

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
binomial(-3, 2)
binomial(1/2, 2)
binomial(-3, -5)
binomial(n, k)
```
```text
n * (n - 2) * (n - 1) / 6
n^2 / 2 - n / 2
6
-1/8
6
binomial(n, k)
```

## Related functions

[`factorial`](factorial.md) · [`pochhammer`](pochhammer.md) · [`expand`](expand.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

# sum

> `sum[k : a .. b](e)`  
> the sum of e for k = a, ..., b.
>
> `sum[k : list](e)`  
> the sum over the elements of a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Sum[e, {k, a, b}]`. With numeric bounds the terms are added exactly. Symbolic or infinite bounds give closed forms for: polynomial summands (`sum[k : 1 .. n](k^2)`); geometric terms and a polynomial times a geometric term (`sum[k : 1 .. n](k 2^k)`); alternating sums (`sum[k : 0 .. inf]((-1)^k/(2 k + 1))` is pi/4); and rational summands, by partial fractions and polygamma (`sum[k : 1 .. n](1/(k (k + 1)))` is n/(n + 1), `sum[k : 1 .. inf](1/k^2)` is pi^2/6, `sum[k : 1 .. inf](1/k^3)` is zeta(3)).
- Hypergeometric terms (the ratio t(k + 1)/t(k) is rational in k: factorials, binomials, pochhammer, Gamma, c^k): the sum from k0 is c pFq(a; b; X) after normalising the start, closed by a summation theorem whose preconditions are decided (Chu-Vandermonde, Gauss with Re(c - a - b) > 0, Kummer, Pfaff-Saalschütz, Dixon, Dougall's 5F4 and 7F6), then the special cases of `hyperSimplify` (Bessel, exp, sin, ...); otherwise the answer is the head (`hypergeometric2F1(a, b, c, z)`, `hypergeometricPFQ(...)`). An infinite sum must converge (p <= q, |X| < 1, or the parameter excess decided at |X| = 1). Finite sums with a symbolic bound also use Gosper's algorithm (`sum[k : 0 .. n](k factorial(k))` is factorial(n + 1) - 1) and, for definite sums sum_k F(n, k), Zeilberger's creative telescoping with boundary terms and Petkovšek's Hyper (`sum[k : 0 .. 2 n]((-1)^k binomial(2 n, k)^3)` is (-1)^n (3n)!/(n!)^3, Dixon); a partial sum of a convergent series without a closed form is the series minus its tail. Every such closed form is checked: exactly at six values of the bound, or numerically against mpmath.
- Sums whose factorial-like arguments depend on m k (m >= 2) use the series multisection with roots of unity: `sum[k : 0 .. inf](binomial(n, 3 k))` is (2^n + 2 cos(n pi/3))/3, `sum[k : 0 .. n](k binomial(n, 2 k))` is n 2^(n - 3) for n >= 2 (piecewise below); terminating sums that stop at n/2 or (n - 1)/2 by parity are summed to infinity or split by parity, (-1)^k binomial(n, 2 k) gives 2^(n/2) cos(pi n/4). Symbols declared positive (`assume(n > 0)` in scripts; `summation.closed_sum(..., assume="n > 1")` in Python) decide the convergence conditions of the summation theorems (Gauss: Re(c - a - b) > 0). Results with polygamma(1, 1/4) are written with Catalan (`sum[k : 0 .. inf]((-1)^k/(2 k + 1)^2)` is Catalan).
- A divergent sum, a pole inside the range or a summand without a closed form is an error that says why (the sum diverges; a pole at k = ...; the denominator does not split into linear factors).
- The variable is local. Sums nest, and also appear in index expressions (`sum[j : 0 .. 2](A[i, j] v[j])`).

## Examples

### Basic examples

```ws
sum[k : 1 .. 100](k)
sum[k : 1 .. 4](1/k)
sum[k : {1, 4, 9}](k)
```
```text
5050
25/12
14
```

### Symbolic

```ws
sum[k : 1 .. n](k^2)
sum[k : 1 .. 3](x^k)
sum[k : 0 .. 2](sum[j : 0 .. k](j))
```
```text
n^3 / 3 + n^2 / 2 + n / 6
x^3 + x^2 + x
4
```

### Closed forms

```ws
sum[k : 1 .. n](k 2^k)
sum[k : 1 .. n](1/(k (k + 1)))
sum[k : 0 .. inf](1/2^k)
```
```text
2^(n + 1) * n - 2^(n + 1) + 2
n / (n + 1)
2
```

### Infinite sums

```ws
sum[k : 1 .. inf](1/k^2)
sum[k : 1 .. inf](1/k^3)
sum[k : 0 .. inf]((-1)^k/(2 k + 1))
sum[k : 0 .. inf]((-1)^(k + 1)/(k + 1))
```
```text
pi^2 / 6
zeta(3)
pi / 4
-log(2)
```

### Parity and multisection

```ws
sum[k : 0 .. n](binomial(n, 2 k))
sum[k : 0 .. inf](binomial(n, 3 k))
sum[k : 0 .. inf]((-1)^k/(2 k + 1)^2)
```
```text
0^n / 2 + 2^(n - 1)
(2^n + 2 * cos(pi * n / 3)) / 3
Catalan
```

### Hypergeometric terms

```ws
sum[k : 0 .. n](binomial(n, k)^2)
sum[k : 0 .. n]((-1)^k binomial(n, k)/(k + 1))
sum[k : 0 .. 2 n]((-1)^k binomial(2 n, k)^3)
sum[k : 0 .. n](binomial(n + k, k)/2^k)
```
```text
factorial(2 * n) / factorial(n)^2
1 / (n + 1)
(-1)^n * factorial(3 * n) / factorial(n)^3
2^n
```

```ws
sum[k : 0 .. inf](1/(factorial(k) factorial(k + 1)))
sum[k : 0 .. inf](pochhammer(a, k) pochhammer(b, k)/(pochhammer(c, k) factorial(k)) z^k)
sum[k : 0 .. inf]((-1)^k/factorial(2 k + 1))
sum[k : 0 .. n](x^k/factorial(k))
```
```text
besselI(1, 2)
hypergeometric2F1(a, b, c, z)
sin(1)
exp(x) - x^(n + 1) * hypergeometric1F1(1, n + 2, x) / factorial(n + 1)
```

## Related functions

[`product`](product.md) · [`table`](table.md) · [`summation.closed_sum`](summation.closed_sum.md) · [`hyper_simplify`](hyper_simplify.md)

## Guides

[Scripts: the language](guide-script-language.md) · [Integration, summation and elliptic integrals](guide-integration.md)

# sum

> `sum[k : a .. b](e)`  
> the sum of e for k = a, ..., b.
>
> `sum[k : list](e)`  
> the sum over the elements of a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Sum[e, {k, a, b}]`. With numeric bounds the terms are added exactly. Symbolic or infinite bounds give closed forms for: polynomial summands (`sum[k : 1 .. n](k^2)`); geometric terms and a polynomial times a geometric term (`sum[k : 1 .. n](k 2^k)`); alternating sums (`sum[k : 0 .. inf]((-1)^k/(2 k + 1))` is pi/4); and rational summands, by partial fractions and polygamma (`sum[k : 1 .. n](1/(k (k + 1)))` is n/(n + 1), `sum[k : 1 .. inf](1/k^2)` is pi^2/6, `sum[k : 1 .. inf](1/k^3)` is zeta(3)).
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

## Related functions

[`product`](product.md) · [`table`](table.md)

## Guides

[Scripts: the language](guide-script-language.md)

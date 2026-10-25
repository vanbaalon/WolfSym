# sum

> `sum[k : a .. b](e)`  
> the sum of e for k = a, ..., b.
>
> `sum[k : list](e)`  
> the sum over the elements of a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Sum[e, {k, a, b}]`. With numeric bounds the terms are added exactly. With a symbolic upper bound and a summand polynomial in k the closed form is found by interpolation and verified: `sum[k : 1 .. n](k^2)`. Infinite sums (`inf` as a bound) are not supported.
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

## Related functions

[`product`](product.md) · [`table`](table.md)

## Guides

[Scripts: the language](guide-script-language.md)

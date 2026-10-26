# product

> `product[k : a .. b](e)`  
> the product of e for k = a, ..., b.
>
> `product[k : list](e)`  
> the product over the elements of a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Product[e, {k, a, b}]`. With numeric bounds the factors are multiplied; an empty range gives 1. With a symbolic upper bound, a rational factor whose numerator and denominator split into linear factors over the rationals gives factorials and Pochhammer symbols: `product[k : 1 .. n](k)` is `factorial(n)`, `product[k : 1 .. n](k + 1/2)` is `pochhammer(3/2, n)`. Otherwise an error says why.

## Examples

### Basic examples

```ws
product[k : 1 .. 5](k)
product[k : 1 .. 0](k)
```
```text
120
1
```

### Symbolic body

```ws
product[k : 1 .. 3](x + k)
expand(product[k : 1 .. 3](x + k))
```
```text
(x + 1) * (x + 2) * (x + 3)
x^3 + 6 * x^2 + 11 * x + 6
```

### Symbolic bounds

```ws
product[k : 1 .. n](k)
product[k : 1 .. n](k + 1/2)
```
```text
factorial(n)
pochhammer(3/2, n)
```

## Related functions

[`sum`](sum.md) · [`table`](table.md) · [`summation.closed_product`](summation.closed_product.md)

## Guides

[Scripts: the language](guide-script-language.md) · [Integration, summation and elliptic integrals](guide-integration.md)

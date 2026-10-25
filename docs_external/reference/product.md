# product

> `product[k : a .. b](e)`  
> the product of e for k = a, ..., b.
>
> `product[k : list](e)`  
> the product over the elements of a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Product[e, {k, a, b}]`. The bounds must be numbers; an empty range gives 1.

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

## Related functions

[`sum`](sum.md) · [`table`](table.md)

## Guides

[Scripts: the language](guide-script-language.md)

# pochhammer

> `pochhammer(a, n)`  
> the rising factorial a (a + 1) ... (a + n - 1) for an integer n >= 0.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Pochhammer[a, n]`. The argument a may be symbolic or numeric; n must be an explicit integer and the product is expanded term by term (not in expanded form).
- `pochhammer(a, 0)` is 1. A negative n is not interpreted (the empty product 1 is returned, unlike Mathematica, which gives 1/((a - 1)(a - 2)...)); symbolic n is an error.

## Examples

### Basic examples

```ws
pochhammer(3, 4)
pochhammer(x, 3)
```
```text
360
x * (x + 1) * (x + 2)
```

### Scope

```ws
pochhammer(1, 5) = factorial(5)
expand(pochhammer(x, 3))
```
```text
120 = 120
x^3 + 3 * x^2 + 2 * x
```

## Related functions

[`factorial`](factorial.md) · [`binomial`](binomial.md) · [`gamma`](gamma.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

# pochhammer

> `pochhammer(a, n)`  
> the rising factorial a (a + 1) ... (a + n - 1); for a negative integer n, 1/((a - |n|) ... (a - 1)).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Pochhammer[a, n]`. The argument a may be symbolic or numeric; for an explicit integer n the product is written out term by term (not in expanded form).
- `pochhammer(a, 0)` is 1, and a negative n gives the reciprocal product, `pochhammer(x, -2)` = 1/((x - 2)(x - 1)). A symbolic n stays `pochhammer(x, n)`.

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
pochhammer(x, -2)
pochhammer(x, n)
```
```text
120 = 120
x^3 + 3 * x^2 + 2 * x
1 / ((x - 2) * (x - 1))
pochhammer(x, n)
```

## Related functions

[`factorial`](factorial.md) · [`binomial`](binomial.md) · [`gamma`](gamma.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

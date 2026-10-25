# coefficient

> `coefficient(e, x, n)`  
> the coefficient of x^n in the expanded e (a polynomial in x).
>
> `coefficient(e, x)`  
> the coefficient of x^1.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Coefficient[e, x, n]`; the exponent defaults to 1 in both. e is expanded first, the other symbols stay in the result. A bare name that has a value is still taken as the symbol (with a warning). `coefficient(e, x, 0)` is the part of e free of x.

## Examples

### Basic examples

```ws
p := (x + 1)^3 (y - 2)
coefficient(p, x, 2)
coefficient(p, x, 0)
```
```text
3 * y - 6
y - 2
```

### Scope

```ws
coefficient(a x^2 + b x + c, x)
coefficient(a x^2 + b x + c, x, 3)
```
```text
b
0
```

## Related functions

[`coefficientList`](coefficientList.md) · [`exponent`](exponent.md) · [`coeff`](coeff.md) · [`coefficients`](coefficients.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

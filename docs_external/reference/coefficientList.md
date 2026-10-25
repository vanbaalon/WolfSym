# coefficientList

> `coefficientList(e, x)`  
> the list {c0, c1, ..., cn} of coefficients of x^0 ... x^n in e.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `CoefficientList[e, x]` (one variable only). Missing powers give 0 entries, the zero polynomial gives `{0}`; e is expanded first.
- Negative powers of x are an error (`coefficientList: negative powers`).

## Examples

### Basic examples

```ws
coefficientList(x^3 + 2x + 5, x)
coefficientList((x + 1)^3, x)
```
```text
{5, 2, 0, 1}
{1, 3, 3, 1}
```

### Scope

```ws
coefficientList(x^2 y + y^3, y)
coefficientList(0, x)
```
```text
{0, x^2, 0, 1}
{0}
```

## Related functions

[`coefficient`](coefficient.md) · [`exponent`](exponent.md) · [`coefficients`](coefficients.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

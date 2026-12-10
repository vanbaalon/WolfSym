# coefficientRules

> `coefficientRules(p, {x1, ..., xk})`  
> the rules {e1, ..., ek} -> coefficient of the monomials of p.
>
> `coefficientRules(p, vars, order)`  
> in the monomial order "Lexicographic", "DegreeLexicographic" or "DegreeReverseLexicographic".

*Module:* `wolfsymb.script`

## Details

- Mathematica: `CoefficientRules[poly, vars]`; p is expanded first; the default order is decreasing lexicographic. Coefficients may contain other symbols. Negative or fractional exponents are an error.

## Examples

### Basic examples

```ws
coefficientRules(x^2 y + 3 x + 5, {x, y})
coefficientRules(a x^2 + b, {x})
```
```text
{{2, 1} -> 1, {1, 0} -> 3, {0, 0} -> 5}
{{2} -> a, {0} -> b}
```

## Related functions

[`coefficientList`](coefficientList.md) · [`keyWrap`](keyWrap.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

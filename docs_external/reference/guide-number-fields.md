# Number fields and factoring over extensions

Factor a polynomial over Q(a) or Q(a, b, ...) for algebraic numbers a, b (radicals, I, root objects), find a primitive element, work with elements of a number field and compute splitting fields of small degree.

## Factoring

- [`factor_over`](factor_over.md) — factor a polynomial over Q(extension), univariate or multivariate.

## Fields and elements

- [`primitive_element`](primitive_element.md) — a primitive element of Q(a1, a2, ...) with each ai as a polynomial in it.
- [`number_field`](number_field.md) — the field Q(alpha) with element arithmetic.
- [`splitting_field`](splitting_field.md) — the splitting field of p over Q as a number field.

## Tutorial

```python
from wolfsymb import *
from wolfsymb.numberfield import *
x = symbol("x")
factor(x**4 + 1, extension=parse("sqrt(2)"))          # (x^2 - sqrt(2) x + 1)(x^2 + sqrt(2) x + 1)
factor_over(parse("x^4 - 10*x^2 + 1"), [parse("sqrt(2)"), parse("sqrt(3)")])   # four linear factors
```

In scripts: `factor(x^4 + 1, extension -> sqrt(2))`, `primitiveElement(sqrt(2), sqrt(3))`, `splittingField(x^3 - 2)`.

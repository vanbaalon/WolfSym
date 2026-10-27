# from_continued_fraction

> `from_continued_fraction(terms)`  
> the exact value of a (periodic) continued fraction.

*Module:* `wolfsymb`

## Details

- A list ending in a list is periodic and gives a quadratic irrational as an expression.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
from_continued_fraction([4, 2, 6, 7])
```
```text
= 415/93
```

```python
from_continued_fraction([1, [1]])
```
```text
= sqrt(5) / 2 + 1/2
```

```python
from_continued_fraction([3, [1, 2]])
```
```text
= sqrt(3) + 2
```

```ws
fromContinuedFraction({1,{2}})
```
```text
sqrt(2)
```

## Returns

int, Fraction or exact expression

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`continued_fraction`](continued_fraction.md) · [`convergents`](convergents.md)

## Guides

[Integers and number theory](guide-number-theory.md)

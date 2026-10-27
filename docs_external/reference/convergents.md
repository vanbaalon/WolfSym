# convergents

> `convergents(x, n=None)`  
> the convergents of a continued fraction, rational or quadratic irrational.

*Module:* `wolfsymb`

## Details

- x is a list of terms, a rational, or an irrational with n.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
convergents([1, 2, 2, 2])
```
```text
= [1, Fraction(3, 2), Fraction(7, 5), Fraction(17, 12)]
```

```python
convergents(sqrt(2), 5)
```
```text
= [1, Fraction(3, 2), Fraction(7, 5), Fraction(17, 12), Fraction(41, 29)]
```

```python
convergents(pi, n=5)
```
```text
= [3, Fraction(22, 7), Fraction(333, 106), Fraction(355, 113), Fraction(103993, 33102)]
```

```ws
convergents({1,2,2,2})
```
```text
{1, 3/2, 7/5, 17/12}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `n` |  | `None` | ``x`` is a list of terms, a rational (all convergents of its expansion) or a quadratic irrational or constant with ``n`` (the first n). |

## Returns

list of int or Fraction

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`continued_fraction`](continued_fraction.md) · [`from_continued_fraction`](from_continued_fraction.md)

## Guides

[Integers and number theory](guide-number-theory.md)

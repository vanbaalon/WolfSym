# integer_digits

> `integer_digits(n, base=10, length=None)`  
> the digits of |n|, most significant first.

*Module:* `wolfsymb`

## Details

- With length: pad on the left with zeros, or keep the last digits, as Mathematica.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
integer_digits(255, 2)
```
```text
= [1, 1, 1, 1, 1, 1, 1, 1]
```

```python
integer_digits(255, base=2)
```
```text
= [1, 1, 1, 1, 1, 1, 1, 1]
```

```python
integer_digits(123, 10, 5)
```
```text
= [0, 0, 1, 2, 3]
```

```python
integer_digits(5, base=2, length=8)
```
```text
= [0, 0, 0, 0, 0, 1, 0, 1]
```

```python
integer_digits(123456, length=3)
```
```text
= [4, 5, 6]
```

```ws
integerDigits(2^20)
```
```text
{1, 0, 4, 8, 5, 7, 6}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `base` |  | `10` |  |
| `length` |  | `None` | With ``length`` the list is padded on the left with zeros or truncated to the last digits, as Mathematica's ``IntegerDigits[n, b, len]``. Example: ``integer_digits(255, 2)`` returns ``[1, 1, 1, 1, 1, 1, 1, 1]``. |

## Returns

list of int

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`continued_fraction`](continued_fraction.md)

## Guides

[Integers and number theory](guide-number-theory.md)

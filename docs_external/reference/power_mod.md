# power_mod

> `power_mod(a, b, m)`  
> a^b mod m, m positive; negative b uses the inverse.

*Module:* `wolfsymb`

## Details

- A non-invertible a with b < 0 raises E_UNDEFINED.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
power_mod(3, -1, 7)
```
```text
= 5
```

```python
power_mod(2, 10**30, 10**9 + 7)
```
```text
= 312267046
```

```ws
powerMod(3, 100, 101)
```
```text
1
```

## Returns

int in 0..m-1

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`chinese_remainder`](chinese_remainder.md) · [`extended_gcd`](extended_gcd.md)

## Guides

[Integers and number theory](guide-number-theory.md)

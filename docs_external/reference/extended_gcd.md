# extended_gcd

> `extended_gcd(a, b, ...)`  
> (g, coefficients) with g = gcd = sum of coefficient*argument.

*Module:* `wolfsymb`

## Details

- Bezout coefficients from the extended Euclidean algorithm; g >= 0. Several arguments are folded left to right.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
g, (s, t) = extended_gcd(240, 46)
g, s*240 + t*46
```
```text
= (2, 2)
```

```ws
extendedGCD(12, 18)
```
```text
{6, {-1, 1}}
```

## Returns

(int, list of int)

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`power_mod`](power_mod.md) · [`chinese_remainder`](chinese_remainder.md)

## Guides

[Integers and number theory](guide-number-theory.md)

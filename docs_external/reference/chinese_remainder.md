# chinese_remainder

> `chinese_remainder(remainders, moduli)`  
> the smallest non-negative solution of the congruences.

*Module:* `wolfsymb`

## Details

- The moduli need not be coprime; inconsistent congruences raise E_UNDEFINED.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
chinese_remainder([2, 3, 2], [3, 5, 7])
```
```text
= 23
```

```python
chinese_remainder([1, 3], [4, 6])
```
```text
= 9
```

```ws
chineseRemainder({2,3,2},{3,5,7})
```
```text
23
```

## Returns

int in 0..lcm-1

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`power_mod`](power_mod.md) · [`extended_gcd`](extended_gcd.md)

## Guides

[Integers and number theory](guide-number-theory.md)

# divisors

> `divisors(n)`  
> the positive divisors of |n| in increasing order.

*Module:* `wolfsymb`

## Details

- n = 0 is an error. At most 10^6 divisors.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
divisors(12)
```
```text
= [1, 2, 3, 4, 6, 12]
```

```python
len(divisors(2**10 * 3**5))
```
```text
= 66
```

```ws
divisors(36)
```
```text
{1, 2, 3, 4, 6, 9, 12, 18, 36}
```

## Returns

list of int

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`divisor_sigma`](divisor_sigma.md) · [`euler_phi`](euler_phi.md)

## Guides

[Integers and number theory](guide-number-theory.md)

# prime

> `prime(n)`  
> the n-th prime, 1-based.

*Module:* `wolfsymb`

## Details

- For 1 <= n <= 9*10^8 (FLINT n_nth_prime).
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
prime(10)
```
```text
= 29
```

```ws
prime(100)
```
```text
541
```

## Returns

int

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`prime_pi`](prime_pi.md) · [`next_prime`](next_prime.md)

## Guides

[Integers and number theory](guide-number-theory.md)

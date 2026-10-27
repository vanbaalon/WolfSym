# prime_pi

> `prime_pi(x)`  
> the number of primes at most x.

*Module:* `wolfsymb`

## Details

- For x up to 2*10^10 (FLINT n_prime_pi); a rational x uses its floor.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
prime_pi(1000)
```
```text
= 168
```

```ws
primePi(10^6)
```
```text
78498
```

## Returns

int

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`prime`](prime.md) · [`next_prime`](next_prime.md)

## Guides

[Integers and number theory](guide-number-theory.md)

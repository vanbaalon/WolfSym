# prime_q

> `prime_q(n, proof=False, details=False)`  
> True when |n| is prime.

*Module:* `wolfsymb`

## Details

- Below 2^64 the test is deterministic (FLINT n_is_prime). Above it uses Baillie-PSW: a False answer is a proof of compositeness; True means no BPSW counterexample is known (none is). proof=True proves primality with FLINT fmpz_is_prime (can be slow beyond a few hundred digits). Like Mathematica, negative primes count and non-integer rationals give False.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
prime_q(2**127 - 1)
```
```text
= True
```

```python
prime_q(561)
```
```text
= False
```

```python
prime_q(2**127 - 1, proof=True, details=True)
```
```text
= (True, True)
```

```ws
primeQ({2, 4, 7})
```
```text
{true, false, true}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `proof` |  | `False` | ``proof=True`` proves a prime answer with FLINT's ``fmpz_is_prime``. |
| `details` |  | `False` | ``details=True`` returns ``(answer, proved)``. Example: ``prime_q(2**127 - 1)`` is True and ``prime_q(561)`` is False (a Carmichael number). |

## Returns

bool, or (answer, proved) with details=True

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`next_prime`](next_prime.md) · [`factor_integer`](factor_integer.md)

## Guides

[Integers and number theory](guide-number-theory.md)

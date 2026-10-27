# next_prime

> `next_prime(n, k=1, proof=False)`  
> the k-th prime above n (below for negative k).

*Module:* `wolfsymb`

## Details

- Above 2^64 the prime is BPSW-probable unless proof=True.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
next_prime(100)
```
```text
= 101
```

```python
next_prime(100, -2)
```
```text
= 89
```

```python
next_prime(1000, k=3)
```
```text
= 1019
```

```python
next_prime(2**100)
```
```text
= 1267650600228229401496703205653
```

```python
next_prime(2**100, proof=True)
```
```text
= 1267650600228229401496703205653
```

```ws
nextPrime(100)
```
```text
101
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `k` |  | `1` |  |
| `proof` |  | `False` | Prime answers above 2**64 are BPSW-probable unless ``proof=True``. Example: ``next_prime(100)`` returns 101; ``next_prime(100, -2)`` returns 89. |

## Returns

int

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`prime`](prime.md) · [`prime_pi`](prime_pi.md)

## Guides

[Integers and number theory](guide-number-theory.md)

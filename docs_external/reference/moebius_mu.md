# moebius_mu

> `moebius_mu(n)`  
> the Moebius function of |n|.

*Module:* `wolfsymb`

## Details

- mu(0) = 0, as Mathematica.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
moebius_mu(30)
```
```text
= -1
```

```python
sum(moebius_mu(d) for d in divisors(360))
```
```text
= 0
```

```ws
moebiusMu(12)
```
```text
0
```

## Returns

int

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`euler_phi`](euler_phi.md) · [`divisors`](divisors.md)

## Guides

[Integers and number theory](guide-number-theory.md)

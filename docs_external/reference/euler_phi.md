# euler_phi

> `euler_phi(n)`  
> Euler's totient of |n|.

*Module:* `wolfsymb`

## Details

- phi(0) = 0, as Mathematica.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
euler_phi(36)
```
```text
= 12
```

```ws
eulerPhi(100)
```
```text
40
```

## Returns

int

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`moebius_mu`](moebius_mu.md) · [`divisor_sigma`](divisor_sigma.md)

## Guides

[Integers and number theory](guide-number-theory.md)

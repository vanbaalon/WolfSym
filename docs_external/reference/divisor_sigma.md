# divisor_sigma

> `divisor_sigma(k, n)`  
> the sum of the k-th powers of the divisors of |n|.

*Module:* `wolfsymb`

## Details

- Argument order as Mathematica. A negative k gives a rational. n = 0 is an error.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
divisor_sigma(1, 12)
```
```text
= 28
```

```python
divisor_sigma(0, 12)
```
```text
= 6
```

```python
divisor_sigma(-1, 6)
```
```text
= 2
```

```ws
divisorSigma(2, 10)
```
```text
130
```

## Returns

int or Fraction

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`divisors`](divisors.md) · [`euler_phi`](euler_phi.md)

## Guides

[Integers and number theory](guide-number-theory.md)

# exp

> `exp(z)`  
> the exponential function eᶻ.

*Module:* `wolfsymb`

## Details

- L0: exp(0) = 1, exp(log(z)) = z, exp(q log z + rest) = z^q exp(rest) for rational q (the principal power), exp(iqπ) = ±1, ±i for integer and half-integer q. Products combine: exp(a) exp(b) → exp(a + b).
- The constant `E` is `exp(1)`.
- In `series`, exp of a principal part becomes a prefactor exp(P); exp of a non-analytic argument stays a whole prefactor.
- Mathematica: `Exp[z]`.

## Examples

### Basic examples

```python
exp(x) * exp(2*x)
```
```text
= exp(3 * x)
```

```python
exp(2*log(x) + 1)
```
```text
= x^2 * exp(1)
```

```python
exp(I*pi/2), exp(I*pi)
```
```text
= (I, -1)
```

```python
series(exp(x), x, 0, 4)
```
```text
= 1 + x + x^2 / 2 + x^3 / 6 + x^4 / 24 + O(x^5)
```

### Scope

```python
series(exp(1/x) * (1 + x), x, 0, 2)
```
```text
= exp(1 / x) * (1 + x + O(x^3))
```

```python
series(exp(sin(x)), x, 0, 4)
```
```text
= 1 + x + x^2 / 2 - x^4 / 8 + O(x^5)
```

```python
evaluate(exp(pi*sqrt(163)), backend='arb', digits=30)
```
```text
= 262537412640768743.999999999999
```

### Possible issues

exp(i q pi) is evaluated only for integer and half-integer q:


```python
exp(I*pi/3)
```
```text
= exp(1/3 * I * pi)
```

### Scripts

```ws
exp(0)
exp(x) exp(2 x)
diff[x](exp(x^2))
```
```text
1
exp(3 * x)
2 * x * exp(x^2)
```

## Algorithms and credits

- Exact values (L0): sin, cos and tan at rational multiples of π with denominator 1, 2, 3, 4 or 6;
  exp(iqπ) for integer and half-integer q; principal branches as in Mathematica (log(−1) = iπ).
- Series through the lazy engine (see `series`); high numeric orders through FLINT's `fmpq_poly_*_series`.
- Numerical values: Arb (F. Johansson, IEEE Trans. Comput. 66 (2017), [arXiv:1611.02831](https://arxiv.org/abs/1611.02831)).

## Related functions

[`series`](series.md) · [`diff`](diff.md) · [`evaluate`](evaluate.md) · [`limit`](limit.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)

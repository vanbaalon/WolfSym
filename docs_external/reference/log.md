# log

> `log(z)`  
> the natural logarithm (principal branch, cut along (−∞, 0]).

*Module:* `wolfsymb`

## Details

- L0: log(1) = 0, log(i) = iπ/2, log(−i) = −iπ/2, log(−1) = iπ (as Mathematica), log(r) → −log(1/r) for rational 0 < r < 1. Nothing else is split: log(6) stays.
- In `series`, log of the leading power gives log(x) in the constant coefficient: log(x(1 + h)) = log x + log(1 + h).
- Mathematica: `Log[z]`.

## Examples

### Basic examples

```python
log(1), log(-1), log(I)
```
```text
= (0, I * pi, 1/2 * I * pi)
```

```python
log(Fraction(1, 2))
```
```text
= -log(2)
```

```python
diff(log(x), x)
```
```text
= 1 / x
```

```python
series(log(1 + x), x, 0, 4)
```
```text
= x - x^2 / 2 + x^3 / 3 - x^4 / 4 + O(x^5)
```

### Scope

```python
series(log(sin(x)), x, 0, 4)
```
```text
= log(x) - x^2 / 6 - x^4 / 180 + O(x^5)
```

```python
series(log(1 + u), u, oo, 3)
```
```text
= log(u) + 1 / u - 1 / (2 * u^2) + 1 / (3 * u^3) + O(1 / u^4)
```

```python
evaluate(log(-2), backend='arb', digits=20)
```
```text
= 0.69314718055994530942 + 3.1415926535897932385*I
```

### Possible issues

log(exp(r)) = r only for real rational r (no branch question); log(exp(I)) stays:


```python
log(E), log(exp(I))
```
```text
= (1, log(exp(I)))
```

### Scripts

```ws
log(1)
log(I)
diff[x](log(x))
```
```text
0
1/2 * I * pi
1 / x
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

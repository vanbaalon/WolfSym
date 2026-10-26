# sech

> `sech(z)`  
> the hyperbolic secant 1/cosh(z).
>
> `csch(z)`  
> the hyperbolic cosecant 1/sinh(z).
>
> `coth(z)`  
> the hyperbolic cotangent cosh(z)/sinh(z).

*Module:* `wolfsymb`

## Details

- Heads of their own (Mathematica Sech, Csch, Coth). sech is even, csch and coth are odd; sech(0) = 1. Derivatives sech' = −sech tanh, csch' = −csch coth, coth' = −csch². Certified values by Arb, series through sinh and cosh.
- Mathematica: `Sech[z], Csch[z], Coth[z]`.

## Examples

### Basic examples

```python
sech(-x), coth(-x)
```
```text
= (sech(x), -coth(x))
```

```python
diff(sech(x), x), diff(coth(x), x)
```
```text
= (-sech(x) * tanh(x), -csch(x)^2)
```

```python
series(sech(x), x, 0, 4)
```
```text
= 1 - x^2 / 2 + 5 * x^4 / 24 + O(x^5)
```

### Scope

```python
integrate(sech(x), x)
```
```text
= 2 * atan(exp(x))
```

```python
equivalent(coth(x)**2 - csch(x)**2, 1)
```
```text
= True
```

### Scripts

```ws
sech(0)
diff[x](coth(x))
csch(-x)
```
```text
1
-csch(x)^2
-csch(x)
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

# sec

> `sec(z)`  
> the secant 1/cos(z).
>
> `csc(z)`  
> the cosecant 1/sin(z).
>
> `cot(z)`  
> the cotangent cos(z)/sin(z).

*Module:* `wolfsymb`

## Details

- Heads of their own (Mathematica Sec, Csc, Cot, which the converter maps to them; LaTeX \sec, \csc, \cot): sec(x) is not rewritten to 1/cos(x) when built.
- L0: values at rational multiples of π with denominator 1, 2, 3, 4, 6 where finite (sec(π/3) = 2); sec is even, csc and cot are odd. Derivatives sec' = sec tan, csc' = −csc cot, cot' = −csc². Certified values by Arb; series through sin and cos; real for real arguments.
- integrate goes through sin and cos and writes the answer with sec, csc, cot again where that is not longer: ∫sec = atanh(sin x) (real and continuous wherever sec is finite), ∫sec³ = sec x tan x/2 + atanh(sin x)/2, ∫csc² = −cot x. trig_to_exp, the zero test (equivalent) and simplify know them (sec² − tan² → 1).
- Mathematica: `Sec[z], Csc[z], Cot[z]`.

## Examples

### Basic examples

```python
sec(pi/3), csc(pi/6), cot(pi/4)
```
```text
= (2, 2, 1)
```

```python
diff(sec(x), x), diff(cot(x), x)
```
```text
= (sec(x) * tan(x), -csc(x)^2)
```

```python
series(sec(x), x, 0, 6)
```
```text
= 1 + x^2 / 2 + 5 * x^4 / 24 + 61 * x^6 / 720 + O(x^7)
```

### Scope

```python
integrate(sec(x), x)
```
```text
= atanh(sin(x))
```

```python
integrate(sec(x)**3, x)
```
```text
= sec(x) * tan(x) / 2 + atanh(sin(x)) / 2
```

```python
simplify(sec(x)**2 - tan(x)**2)
```
```text
= 1
```

```python
evaluate(csc(Fraction(1, 3)), backend='arb', digits=20)
```
```text
= 3.0562842545795193205
```

```python
to_mathematica(cot(x)), latex(sec(x))
```
```text
= ('Cot[x]', '\\sec\\left(x\\right)')
```

### Properties and relations

```python
equivalent(cot(x)*tan(x), 1)
```
```text
= True
```

```python
trig_to_exp(sec(x))
```
```text
= 2 / (exp(-I * x) + exp(I * x))
```

### Scripts

```ws
sec(pi/3)
diff[x](sec(x))
integrate(sec(x), x)
cot(pi/4)
csc(pi/6)
```
```text
2
sec(x) * tan(x)
atanh(sin(x))
1
2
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

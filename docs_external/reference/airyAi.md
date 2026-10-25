# airyAi

> `airyAi(z), airyBi(z)`  
> the Airy functions (entire).
>
> `airyAiPrime(z), airyBiPrime(z)`  
> their derivatives.

*Module:* `wolfsymb`

## Details

- Derivatives close Airy's equation: Ai′ = airyAiPrime, airyAiPrime′ = z Ai. Mathematica `AiryAi`, `AiryAiPrime`; LaTeX Ai, Ai′. No C code.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `AiryAi[z]`.

## Examples

### Basic examples

```python
evaluate(airyAi(1), backend='arb', digits=20)
```
```text
= 0.13529241631288141552
```

```python
diff(airyAi(x), x, 2)
```
```text
= x * airyAi(x)
```

```python
series(airyBi(x), x, 0, 4)
```
```text
= airyBi(0) + x * airyBiPrime(0) + x^3 * airyBi(0) / 6 + x^4 * airyBiPrime(0) / 12 + O(x^5)
```

### Scripts

```ws
N(airyAi(0), 10)
N(airyAiPrime(0), 10)
N(airyBi(0), 10)
N(airyBiPrime(0), 10)
```
```text
0.3550280539
-0.2588194038
0.6149266274
0.4482883574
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

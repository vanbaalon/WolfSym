# sign

> `sign(x)`  
> −1, 0 or 1 for real x (not the phase of a complex number).
>
> `unitStep(x)`  
> 0 for x < 0 and 1 for x ≥ 0 (unitStep(0) = 1, as Mathematica's `UnitStep`).

*Module:* `wolfsymb`

## Details

- L0: exact on numbers and on `positive=True` / `negative=True` symbols; sign(sign(x)) = sign(x).
- Mathematica `Sign` (real arguments; Mathematica's complex Sign z/|z| is not supported), `UnitStep`; LaTeX sgn, θ.
- Real arguments only: a non-real number raises `UnsupportedDomainError`. Arb: a value next to a jump is decided at higher precision; a ball that stays on the jump raises `NumericalPrecisionError` (no value is guessed). `codegen.compile`: C floor/ceil/trunc/rint, NAN in, NAN out; complex code takes real input and gives NAN otherwise. Derivatives stay unevaluated derivative heads (never a zero derivative across a jump); no series.
- Mathematica: `Sign[x]`.

## Examples

### Basic examples

```python
sign(-3), sign(0), unitStep(0)
```
```text
= (-1, 0, 1)
```

```python
p = symbol('p', positive=True)
sign(p), unitStep(-p)
```
```text
= (1, unitStep(-p))
```

### Possible issues

```python
# raises: sign is not the complex phase
sign(I)
```
```text
! UnsupportedDomainError: 'sign' takes real values; a non-real number was given
```

### Scripts

```ws
sign(-3)
unitStep(2)
unitStep(-2)
```
```text
-1
1
0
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

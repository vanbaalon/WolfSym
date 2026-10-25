# truth

> `truth(c, substitutions=None, digits=30)`  
> True, False or Unknown.

*Module:* `wolfsymb`

## Details

- Exact first (the constructors fold numbers), then certified ball arithmetic, then (for equality) the exact zero test. Free symbols left over, values on a boundary that balls cannot separate, or undecidable equality give `Unknown`, whose `bool()` raises.

## Examples

### Basic examples

```python
truth(lt(pi, Fraction(22, 7)))
```
```text
= True
```

```python
truth(lt(x, 1)), truth(lt(x, 1), {x: 0})
```
```text
= (Unknown, True)
```

### Options

```python
truth(lt(x, 1), substitutions={x: 0}, digits=20)
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `substitutions` | Mapping \| None | `None` | a mapping symbol -> value applied first |
| `digits` | int | `30` | correct significant digits of numerical results |

## Algorithms and credits

- Exact values (L0): sin, cos and tan at rational multiples of π with denominator 1, 2, 3, 4 or 6;
  exp(iqπ) for integer and half-integer q; principal branches as in Mathematica (log(−1) = iπ).
- Series through the lazy engine (see `series`); high numeric orders through FLINT's `fmpq_poly_*_series`.
- Numerical values: Arb (F. Johansson, IEEE Trans. Comput. 66 (2017), [arXiv:1611.02831](https://arxiv.org/abs/1611.02831)).

## Related functions

[`series`](series.md) · [`diff`](diff.md) · [`evaluate`](evaluate.md) · [`limit`](limit.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)

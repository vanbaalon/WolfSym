# piecewise

> `piecewise([(v1, c1), ..., (vk, ck)], default=0)`  
> the first value whose condition holds, else the default.

*Module:* `wolfsymb`

## Details

- L0: branches with a false condition are dropped; a true condition ends the list; no branch left gives the default.
- Lazy: evaluation (Arb and generated C code) decides the conditions in order and evaluates only the chosen branch; an undecided condition raises `NumericalPrecisionError` (Arb) or gives NAN (C).
- Derivative: the piecewise of the derivatives (undefined on the boundaries). Mathematica `Piecewise[{{v, c}, ...}, d]` (default 0 when omitted); LaTeX `cases`. Scripts: `if(c, a, b)` with an undecided c gives piecewise(a, c, b).
- Evaluation: certified balls (`evaluate`, `truth`); a predicate used as a value is 1 or 0, an undecided one raises `NumericalPrecisionError` after raising the precision. `codegen.compile`: 1.0 / 0.0, NAN when an operand is NAN or (complex code) an ordered value is not real.
- Mathematica: `Piecewise[{{v1, c1}, ...}, d]`.

## Examples

### Basic examples

```python
pw = piecewise([(0, le(x, 0))], default=log(x))
pw
```
```text
= piecewise(0, x <= 0, log(x))
```

```python
[substitute(pw, {x: v}) for v in (-1, 0, 2)]
```
```text
= [0, 0, log(2)]
```

```python
diff(piecewise([(x**2, lt(x, 0))], default=sin(x)), x)
```
```text
= piecewise(2 * x, x < 0, cos(x))
```

```python
to_mathematica(pw)
```
```text
= Piecewise[{{0, x <= 0}}, Log[x]]
```

### Scripts

```ws
piecewise({{x, x < 0}}, 1)
if(1 < 2, a, b)
```
```text
piecewise(x, x < 0, 1)
a
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `default` |  | `0` | Value used when no condition holds (default 0, as Piecewise in Mathematica). |

## Algorithms and credits

- Exact values (L0): sin, cos and tan at rational multiples of π with denominator 1, 2, 3, 4 or 6;
  exp(iqπ) for integer and half-integer q; principal branches as in Mathematica (log(−1) = iπ).
- Series through the lazy engine (see `series`); high numeric orders through FLINT's `fmpq_poly_*_series`.
- Numerical values: Arb (F. Johansson, IEEE Trans. Comput. 66 (2017), [arXiv:1611.02831](https://arxiv.org/abs/1611.02831)).

## Related functions

[`series`](series.md) · [`diff`](diff.md) · [`evaluate`](evaluate.md) · [`limit`](limit.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)

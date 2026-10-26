# polylog.mzv

> `polylog.mzv(s1, ..., sk, digits=30)`  
> the multiple zeta value (or Euler sum, negative indices) as a certified ball.
>
> `polylog.mzv(*s, digits=d, output="mpmath", method="holder"|"akhilesh"|"auto")`  
> chooses the output type and the evaluator.

*Module:* `wolfsymb.polylog`

## Details

- Two evaluators with proved tail bounds: Hölder convolution at p = 2 (all words, converges like 2⁻ⁿ) and Akhilesh's double tails (positive words, 4⁻ⁿ); `method="auto"` picks by predicted cost.
- Values are cached per word and precision.

## Definition

$$\zeta(s_1,\ldots,s_k) = \sum_{n_1 > \cdots > n_k \ge 1} \prod_{j=1}^{k} \frac{\sigma_j^{\,n_j}}{n_j^{|s_j|}},\qquad \sigma_j = \operatorname{sign}(s_j),$$

with weight $|s_1| + \cdots + |s_k|$ and depth $k$; negative indices give alternating (Euler)
sums. The sum converges unless $s_1 = 1$.

## Examples

### Basic examples

```python
polylog.mzv(2, 1, digits=30)
```
```text
= 1.20205690315959428539973816151
```

```python
polylog.mzv(3, 5, 3, digits=60)
```
```text
= 0.00263007258764746734524847638164362692118270635808216827600459
```

### Scope

```python
polylog.mzv(-1, digits=25)
```
```text
= -0.6931471805599453094172321
```

```python
polylog.mzv(2, -1, digits=25)
```
```text
= -0.5082152128046848508121316
```

### Options

```python
polylog.mzv(5, 3, digits=40, output='mpmath')
```
```text
= 0.0377076729848475440113047822936599148226
```

```python
polylog.mzv_method([(3, 5, 3)], digits=1000)
```
```text
= {'method': 'holder', 'cost_holder': 12276113.4375, 'cost_akhilesh': 18147330.68825067}
```

```python
polylog.mzv(3, 2, digits=20, method='holder')
```
```text
= 0.22881039760335375977
```

```python
polylog.mzv(3, 2, digits=20, method='akhilesh')
```
```text
= 0.22881039760335375977
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |
| `output` | str | `'ball'` | Return type of the value: 'ball' (default) gives a Ball, a certified enclosure with real and imaginary parts and a radius; 'complex' gives a Python complex; 'mpmath' gives an mpmath mpf (mpc when the imaginary part is nonzero) at digits + 10 working digits; any other string raises ValueError. |
| `method` | str | `'auto'` | ``method``: "holder" (the Hölder convolution at p = 2, all signed words), "akhilesh" (Akhilesh's double tails, positive words), or "auto" (the one with the smaller predicted cost; see :func:`mzv_method`). |

## Algorithms and credits

- Hölder convolution: J. M. Borwein, D. M. Bradley, D. J. Broadhurst, P. Lisoněk, *Special values of
  multiple polylogarithms*, Trans. AMS 353 (2001), [arXiv:math/9910045](https://arxiv.org/abs/math/9910045).
- Double tails: P. Akhilesh, *Double tails of multiple zeta values*, J. Number Theory 170 (2017);
  *Multiple zeta values and multiple Apéry-like sums*, J. Number Theory 226 (2021),
  [arXiv:2105.12156](https://arxiv.org/abs/2105.12156).
- Multiple polylogarithms: J. Vollinga, S. Weinzierl, *Numerical evaluation of multiple
  polylogarithms*, Comput. Phys. Commun. 167 (2005), [arXiv:hep-ph/0410259](https://arxiv.org/abs/hep-ph/0410259).
- Harmonic polylogarithms: E. Remiddi, J. A. M. Vermaseren, Int. J. Mod. Phys. A 15 (2000),
  [arXiv:hep-ph/9905237](https://arxiv.org/abs/hep-ph/9905237); branch conventions as in D. Maître,
  *HPL, a Mathematica implementation of the harmonic polylogarithms* (2006), [arXiv:hep-ph/0507152](https://arxiv.org/abs/hep-ph/0507152).
- Ball arithmetic: FLINT/Arb, F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius
  interval arithmetic*, IEEE Trans. Comput. 66 (2017), [arXiv:1611.02831](https://arxiv.org/abs/1611.02831).

## Related functions

[`polylog.mzv_batch`](polylog.mzv_batch.md) · [`polylog.euler_sum`](polylog.euler_sum.md) · [`zeta`](zeta.md) · [`polylog.mzv_method`](polylog.mzv_method.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

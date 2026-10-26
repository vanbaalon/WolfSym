# polylog.euler_sum

> `polylog.euler_sum(s1, ..., sk, signs=(σ1, ..., σk), digits=30)`  
> the alternating sum ζ(s; σ), from separate signs or signed indices.

*Module:* `wolfsymb.polylog`

## Details

- Two equivalent inputs: signed indices (−2 means index 2 with sign −1), or positive indices with `signs=(±1, …)`, one sign per index.
- The value is a certified ball (`output='ball'`, default); divergent words (s1 = 1 with sign +1) raise.

## Definition

$$\zeta(s_1,\ldots,s_k) = \sum_{n_1 > \cdots > n_k \ge 1} \prod_{j=1}^{k} \frac{\sigma_j^{\,n_j}}{n_j^{|s_j|}},\qquad \sigma_j = \operatorname{sign}(s_j),$$

with weight $|s_1| + \cdots + |s_k|$ and depth $k$; negative indices give alternating (Euler)
sums. The sum converges unless $s_1 = 1$.

## Examples

### Basic examples

```python
polylog.euler_sum(2, 1, signs=(-1, 1), digits=25)
```
```text
= 0.1502571128949492856749673
```

```python
polylog.euler_sum(-2, 1, digits=25)
```
```text
= 0.1502571128949492856749673
```

### Options

```python
polylog.euler_sum(2, 1, digits=15, output='complex')
```
```text
= (1.2020569031595942+0j)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `signs` |  | `None` | Alternating sum zeta(s; sigma): either signed indices (as in :func:`mzv`) or positive indices with ``signs`` (a sequence of +1/-1, one per index). |
| `digits` | int | `30` | correct significant digits of numerical results |
| `output` | str | `'ball'` | Return type of the value: 'ball' (default) gives a Ball, a certified enclosure with real and imaginary parts and a radius; 'complex' gives a Python complex; 'mpmath' gives an mpmath mpf (mpc when the imaginary part is nonzero) at digits + 10 working digits; any other string raises ValueError. |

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

[`polylog.mzv`](polylog.mzv.md) · [`mzv`](mzv.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

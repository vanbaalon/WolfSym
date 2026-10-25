# zeta

> `zeta(s)`  
> the Riemann zeta function ζ(s).
>
> `zeta(s1, s2, ..., sk)`  
> the multiple zeta value ζ(s₁,…,s_k) (k ≥ 2); a negative index is an alternating slot.

*Module:* `wolfsymb`

## Details

- `zeta(s)` with one argument is always the Riemann function (also for negative s); a depth-1 alternating sum is `mzv(-s)`.
- Multiple zeta values are stored as the head `mzv` and printed `zeta(...)`; in Mathematica syntax they are `MZV[...]`.
- Values: `evaluate(..., backend="arb")` (certified, see `polylog.mzv`); exact reduction: `zeta_reduce`.

## Definition

$$\zeta(s_1,\ldots,s_k) = \sum_{n_1 > \cdots > n_k \ge 1} \prod_{j=1}^{k} \frac{\sigma_j^{\,n_j}}{n_j^{|s_j|}},\qquad \sigma_j = \operatorname{sign}(s_j),$$

with weight $|s_1| + \cdots + |s_k|$ and depth $k$; negative indices give alternating (Euler)
sums. The sum converges unless $s_1 = 1$.

## Examples

### Basic examples

```python
zeta(3)
```
```text
= zeta(3)
```

```python
zeta(3, 2)
```
```text
= zeta(3, 2)
```

```python
evaluate(zeta(2, 1), backend='arb', digits=25)
```
```text
= 1.202056903159594285399738
```

### Scope

```python
zeta(-1)
```
```text
= zeta(-1)
```

```python
zeta(-2, 1)
```
```text
= zeta(-2, 1)
```

```python
to_mathematica(zeta(5, 3))
```
```text
= MZV[5, 3]
```

```python
series(zeta(1 + symbol('e')), symbol('e'), 0, 2)
```
```text
= 1 / e + EulerGamma - e * stieltjesGamma(1) + e^2 * stieltjesGamma(2) / 2 + O(e^3)
```

### Properties and relations

```python
zeta_reduce(zeta(2, 1))
```
```text
= zeta(3)
```

```python
zeta_reduce(zeta(4))
```
```text
= pi^4 / 90
```

### Scripts

```ws
zeta(2)
zeta(0)
N(zeta(3), 12)
```
```text
zeta(2)
zeta(0)
1.20205690316
```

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

[`mzv`](mzv.md) · [`zeta_reduce`](zeta_reduce.md) · [`polylog.mzv`](polylog.mzv.md) · [`eta`](eta.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

# mpl

> `mpl(y, a1, ..., an)`  
> Goncharov's multiple polylogarithm G(a₁,…,a_n; y) as an expression.

*Module:* `wolfsymb`

## Details

- Letters in {0, ±1} turn into HPLs (H(1; x) = −G(1; x): every letter +1 gives a sign).
- The derivative is the full total differential (letters may be symbolic). Mathematica syntax: `G[{a1, ..., an}, y]`.

## Definition

$G(a_1,\ldots,a_n;y) = \int_0^y \frac{dt}{t - a_1}\,G(a_2,\ldots,a_n;t)$, $G(;y) = 1$.

## Examples

### Basic examples

```python
mpl(y, 1)
```
```text
= log(1 - y)
```

```python
mpl(y, 2, 3)
```
```text
= mpl(y, 2, 3)
```

```python
evaluate(mpl(Fraction(1, 2), 2, 3), backend='arb', digits=20)
```
```text
= 0.026685353516925802732
```

### Scripts

```ws
mpl(y, 1)
N(mpl(1/2, 0, 1), 10)
```
```text
log(1 - y)
-0.5822405265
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

[`hpl`](hpl.md) · [`polylog.G`](polylog.G.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

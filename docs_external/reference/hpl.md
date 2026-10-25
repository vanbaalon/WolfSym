# hpl

> `hpl(x, m1, ..., mk)`  
> the harmonic polylogarithm H(m₁,…,m_k; x) as an expression (letters −1, 0, 1).

*Module:* `wolfsymb`

## Details

- L0 rules: empty word → 1; all-zero words → logᵏ x/k!; H(w; 0) = 0; H(−1; x) = log(1+x), H(1; x) = −log(1−x); at x = ±1 MZVs and Euler sums.
- Derivative: d/dx H(m, w; x) = f_m(x) H(w; x), f₀ = 1/x, f₁ = 1/(1−x), f₋₁ = 1/(1+x).
- Mathematica syntax: `HPL[{m1, ..., mk}, x]` (Maître's package).

## Definition

$H(a_1,\ldots,a_n;x) = \int_0^x f_{a_1}(t)\,H(a_2,\ldots,a_n;t)\,dt$, $f_0(t) = 1/t$, $f_1(t) = 1/(1-t)$, $f_{-1}(t) = 1/(1+t)$.

## Examples

### Basic examples

```python
hpl(x, 0, 1)
```
```text
= hpl(x, 0, 1)
```

```python
diff(hpl(x, 1, 0, 1), x)
```
```text
= hpl(x, 0, 1) / (1 - x)
```

```python
hpl(1, 0, 1)
```
```text
= zeta(2)
```

```python
evaluate(hpl(Fraction(1, 3), 0, 1), backend='arb', digits=20)
```
```text
= 0.36621322997706348762
```

### Scope

```python
to_mathematica(hpl(x, -1, 0, 1))
```
```text
= HPL[{-1, 0, 1}, x]
```

```python
hpl(x, 0, 0)
```
```text
= log(x)^2 / 2
```

### Scripts

```ws
hpl(x, 0, 1)
N(hpl(1/2, 0, 1), 10)
```
```text
hpl(x, 0, 1)
0.5822405265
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

[`mpl`](mpl.md) · [`polylog.hpl`](polylog.hpl.md) · [`zeta`](zeta.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

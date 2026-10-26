# polylog.mzv_batch

> `polylog.mzv_batch(words, digits=30)`  
> many MZVs / Euler sums at once; words sharing suffixes share their sums.

*Module:* `wolfsymb.polylog`

## Details

- Words are tuples of indices (negative = alternating). Words sharing suffixes share their nested sums, so a batch is cheaper than separate calls.
- `method='auto'` picks Hölder convolution or Akhilesh's double tails by predicted cost (`polylog.mzv_method` shows the choice).

## Examples

### Basic examples

```python
polylog.mzv_batch([(2, 1), (3,), (2, 2)], digits=20)
```
```text
= [Ball(real='1.2020569031595942854', imag='0', radius=2.07e-25, certified=True), Ball(real='1.2020569031595942854', imag='0', radius=1.30e-26, certified=True), Ball(real='0.81174242528335364364', imag='0', radius=1.04e-25, certified=True)]
```

### Options

```python
polylog.mzv_batch([(2,), (3, 2)], digits=20, method='holder', output='complex')
```
```text
= [(1.6449340668482264+0j), (0.22881039760335375+0j)]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |
| `output` | str | `'ball'` | Return type of the value: 'ball' (default) gives a Ball, a certified enclosure with real and imaginary parts and a radius; 'complex' gives a Python complex; 'mpmath' gives an mpmath mpf (mpc when the imaginary part is nonzero) at digits + 10 working digits; any other string raises ValueError. |
| `method` | str | `'auto'` | Evaluation algorithm: 'holder' (Hoelder convolution at p = 2, handles all signed words), 'akhilesh' (Akhilesh's double tails, positive words only) or 'auto' (default, the one with the smaller predicted cost, see mzv_method); any other string raises ValueError. |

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

[`polylog.mzv`](polylog.mzv.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

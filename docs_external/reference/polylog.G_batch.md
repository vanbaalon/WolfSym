# polylog.G_batch

> `polylog.G_batch(words, y, digits=30)`  
> many G functions at one argument.

*Module:* `wolfsymb.polylog`

## Details

- The words are lists of letters, all at the same argument y; letters are identified by exact value, so common letters and suffixes are evaluated once.
- Options as in `polylog.G` (`digits`, `side`, `output`).

## Examples

### Basic examples

```python
polylog.G_batch([[2], [2, 3]], Fraction(1, 2), digits=15)
```
```text
= [Ball(real='-0.287682072451781', imag='0', radius=6.78e-21, certified=True), Ball(real='0.0266853535169258', imag='0', radius=4.24e-22, certified=True)]
```

### Options

```python
polylog.G_batch([[0, 1], [1, 0]], Fraction(1, 2), digits=15, output='complex')
```
```text
= [(-0.5822405264650125+0j), (1.0626935403832138+0j)]
```

```python
polylog.G_batch([[0, 1]], 2, digits=15, side=-1)
```
```text
= [Ball(real='-2.46740110027234', imag='2.17758609030360', radius=5.43e-20, certified=True)]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |
| `side` | int | `1` | Side of a branch cut on which a real argument or letter that lies on it is read: +1 (default) means x + i*0 (from above), -1 means x - i*0 (from below); any other value raises UnsupportedDomainError. |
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

[`polylog.G`](polylog.G.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

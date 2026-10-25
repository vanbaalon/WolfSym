# polylog.hpl

> `polylog.hpl(word, x, digits=30)`  
> H(word; x) for x anywhere in the complex plane, as a certified ball.
>
> `polylog.hpl(word, x, side=-1)`  
> takes x − i0 on the branch cuts (default x + i0, as Maître's HPL).

*Module:* `wolfsymb.polylog`

## Details

- Values of all suffixes are transported along a path from 0 by Taylor steps of ratio ≤ 1/2; x = ±1 goes through the MZV engine.
- Divergent endpoint values (e.g. H(1; 1)) raise instead of returning a number.

## Examples

### Basic examples

```python
polylog.hpl([0, 1], Fraction(1, 2), digits=25)
```
```text
= 0.5822405264650125059026563
```

```python
polylog.hpl([1, 0, -1], 3, digits=20)
```
```text
= -2.5574674777230835439 + 2.5838563900249850146*I
```

### Options

```python
polylog.hpl([1], 3, digits=15, side=-1)
```
```text
= -0.693147180559945 + -3.14159265358979*I
```

```python
polylog.hpl([0, 1], Fraction(1, 2), digits=15, output='complex')
```
```text
= (0.5822405264650125+0j)
```

```python
polylog.hpl([0, 1], 2, digits=15, side=-1)
```
```text
= 2.46740110027234 + -2.17758609030360*I
```

### Possible issues

```python
# raises: H(1; 1) diverges
polylog.hpl([1], 1)
```
```text
! UnsupportedDomainError: G: the word diverges (its first letter equals the argument)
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

[`hpl`](hpl.md) · [`polylog.hpl_batch`](polylog.hpl_batch.md) · [`polylog.G`](polylog.G.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

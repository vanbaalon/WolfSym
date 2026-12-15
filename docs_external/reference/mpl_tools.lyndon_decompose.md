# mpl_tools.lyndon_decompose

> `lyndon_decompose(expr, order=None)`  
> every G and HPL as a polynomial, under the shuffle product, in G (HPL) of Lyndon words; extract_zeros shuffles out trailing zeros, to_classical writes logarithms and Li_n.

*Module:* `wolfsymb.mpl_tools`

## Details

- Radford's theorem: for the Lyndon factorisation w = l1 l2 … lk, l1 ш … ш lk = α w + smaller words; the letters are ordered by order (HPLs: 0 < 1 < −1 as PolyLogTools).

## Examples

### Basic examples

```python
lyndon_decompose(parse('hpl(x, 1, 0, 0)'))
```
```text
= hpl(x, 0, 0, 1) - log(x)^2 * log(1 - x) / 2 - hpl(x, 0, 1) * log(x)
```

```python
extract_zeros(parse('mpl(z, a, 0)'))
```
```text
= log(z) * mpl(z, a) - mpl(z, 0, a)
```

```python
to_classical(parse('mpl(z, 0, 0, a) + hpl(x, 0, 0, 1)'))
```
```text
= polyLog(3, x) - polyLog(3, z / a)
```

### Options

```python
lyndon_decompose(parse('mpl(z, a, b)'), order=[parse('b'), parse('a')])
```
```text
= mpl(z, a) * mpl(z, b) - mpl(z, b, a)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `order` |  | `None` | the monomial order ("lex", "grevlex", ...) or the series order, as in the forms above |

## Algorithms and credits

- Functionality and conventions after *PolyLogTools*: C. Duhr, F. Dulat, *PolyLogTools — polylogs for the masses*,
  JHEP 08 (2019) 135, [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Lyndon words and the shuffle algebra: D. E. Radford, J. Algebra 58 (1979) 432; C. Reutenauer, *Free Lie algebras*.
- The Lie coalgebra of symbols and the classical-polylogarithm criterion: A. B. Goncharov,
  [math/0208144](https://arxiv.org/abs/math/0208144); A. B. Goncharov, M. Spradlin, C. Vergu, A. Volovich,
  [arXiv:1006.5703](https://arxiv.org/abs/1006.5703); C. Duhr, H. Gangl, J. R. Rhodes,
  [arXiv:1110.0458](https://arxiv.org/abs/1110.0458).

## Related functions

[`symbol_calculus.is_classical`](symbol_calculus.is_classical.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

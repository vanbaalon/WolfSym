# mpl_tools.g_to_li

> `g_to_li(expr)`  
> G without trailing zeros as polyLog, nielsenPolyLog(n, p, z) = S_{n,p}(z) or multiPolyLog(m1, …, mk, x1, …, xk) = Σ_{0<n1<…<nk} x1^n1 … xk^nk/(n1^m1 … nk^mk); li_to_g is the inverse. Both heads evaluate numerically through G.

*Module:* `wolfsymb.mpl_tools`

## Details

- G(0^(m1−1), a1, …, 0^(mk−1), ak; z) = (−1)^k Li_{mk…m1}(a(k−1)/ak, …, a1/a2, z/a1) (PolyLogTools eq. (6)); S_{n,p}(z) = (−1)^p G(0^n, 1^p; z). Mathematica: PolyLog[n, p, z] and MultiPolyLog[{m}, {x}].

## Examples

### Basic examples

```python
g_to_li(parse('mpl(z, 0, a, 0, 0, b)'))
```
```text
= multiPolyLog(3, 2, a / b, z / a)
```

```python
g_to_li(parse('mpl(z, 0, a, a)'))
```
```text
= nielsenPolyLog(1, 2, z / a)
```

```python
li_to_g(parse('multiPolyLog(3, 2, x, y)'))
```
```text
= mpl(1, 0, 1 / y, 0, 0, 1 / (x * y))
```

## Algorithms and credits

- Functionality and conventions after *PolyLogTools*: C. Duhr, F. Dulat, *PolyLogTools — polylogs for the masses*,
  JHEP 08 (2019) 135, [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Lyndon words and the shuffle algebra: D. E. Radford, J. Algebra 58 (1979) 432; C. Reutenauer, *Free Lie algebras*.
- The Lie coalgebra of symbols and the classical-polylogarithm criterion: A. B. Goncharov,
  [math/0208144](https://arxiv.org/abs/math/0208144); A. B. Goncharov, M. Spradlin, C. Vergu, A. Volovich,
  [arXiv:1006.5703](https://arxiv.org/abs/1006.5703); C. Duhr, H. Gangl, J. R. Rhodes,
  [arXiv:1110.0458](https://arxiv.org/abs/1110.0458).

## Related functions

[`mpl_tools.lyndon_decompose`](mpl_tools.lyndon_decompose.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

# symbol_calculus.coproduct_component

> `coproduct_component(f, parts)`  
> the coproduct component Δ_{n1,…,nk}(f) as Σ c CT(f1, …, fk), fi of weight ni.

*Module:* `wolfsymb.symbol_calculus`

## Details

- (Δ_{n1…n(k−1)} ⊗ id) Δ_{n−nk, nk} (PolyLogTools eq. (24)); the two-factor component is symbol_calculus.coaction.

## Examples

### Basic examples

```python
coproduct_component(parse('polyLog(4, x)'), [1, 1, 2])
```
```text
= -CT(log(1 - x), log(x), log(x)^2) / 2
```

```python
coproduct_component(parse('polyLog(3, x)'), [2, 1])
```
```text
= CT(hpl(x, 0, 1), log(x))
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

[`symbol_calculus.coaction`](symbol_calculus.coaction.md) · [`symbol_calculus.is_classical`](symbol_calculus.is_classical.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

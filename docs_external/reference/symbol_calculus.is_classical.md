# symbol_calculus.is_classical

> `is_classical(f)`  
> whether δ_(p,n−p) of the symbol of the weight-n function f vanishes for 2 ≤ p ≤ n − 2 (the criterion for classical polylogarithms); cobracket, product_projector and antipode give the pieces.

*Module:* `wolfsymb.symbol_calculus`

## Details

- Π = ρ/n with ρ(a1…an) = ρ(a1…a(n−1)) ⊗ an − ρ(a2…an) ⊗ a1 kills products; δ_(p,q)(w) = Π(w[:p]) ⊗ Π(w[p:]) − Π(w[q:]) ⊗ Π(w[:q]).
- At weight 4 the criterion is a theorem (Goncharov); beyond it is conjectured.

## Examples

### Basic examples

```python
is_classical(parse('polyLog(4, x)'))
```
```text
= True
```

```python
nonclassical_components(symbol_of(parse('mpl(1, 0, 1/x, 0, 1/(x*y))')))
```
```text
= [2]
```

```python
product_projector(symbol_of(parse('polyLog(2, x)*log(y)')))
```
```text
= 0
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

[`symbol_calculus.coaction`](symbol_calculus.coaction.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

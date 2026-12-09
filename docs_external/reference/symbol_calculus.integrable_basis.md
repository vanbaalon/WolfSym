# symbol_calculus.integrable_basis

> `integrable_basis(letters, w)`  
> an exact basis of the integrable symbols of weight w, as sums c SB(...) with rational c.
>
> `integrable_basis(letters, w, first_entries, last_entries=L, steinmann=P, adjacency=Q)`  
> with the same constraints as integrable_dimensions.

*Module:* `wolfsymb.symbol_calculus`

## Details

- Each weight is built modulo 62-bit primes in the coproduct-tensor representation (H_k in RREF over H_(k−1) ⊗ A), then lifted to Q by Chinese remaindering and rational reconstruction until two successive lifts agree; the result is the canonical row-reduced basis, expanded to words.
- The expansion is refused beyond max_terms words (default 2·10⁶); the dimensions alone come from integrable_dimensions at any weight.

## Examples

### Basic examples

```python
integrable_basis([x, 1 - x], 2, last_entries=[x])
```
```text
= [SB(x, x), SB(1 - x, x)]
```

```python
B = integrable_basis([x, y, 1 - x - y], 2)
len(B), all(is_integrable(b) for b in B)
```
```text
= (6, True)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `last_entries` |  | `None` |  |
| `steinmann` |  | `None` |  |
| `adjacency` |  | `None` |  |
| `max_terms` | int | `2000000` |  |

## Algorithms and credits

- Symbols of polylogarithms: A. B. Goncharov, *Galois symmetries of fundamental groupoids and noncommutative
  geometry*, Duke Math. J. 128 (2005) 209, [math/0208144](https://arxiv.org/abs/math/0208144); A. B. Goncharov,
  M. Spradlin, C. Vergu, A. Volovich, *Classical polylogarithms for amplitudes and Wilson loops*,
  [arXiv:1006.5703](https://arxiv.org/abs/1006.5703); C. Duhr, H. Gangl, J. R. Rhodes, *From polygons and symbols to
  polylogarithmic functions*, [arXiv:1110.0458](https://arxiv.org/abs/1110.0458); conventions of C. Duhr,
  *Mathematical aspects of scattering amplitudes*, [arXiv:1411.7538](https://arxiv.org/abs/1411.7538).
- Total-differential recursion and the hexagon alphabet: L. J. Dixon, J. M. Drummond, J. M. Henn,
  [arXiv:1108.4461](https://arxiv.org/abs/1108.4461); dimensions of integrable spaces: S. Caron-Huot, L. J. Dixon,
  F. Dulat, M. von Hippel, A. J. McLeod, G. Papathanasiou, [arXiv:1906.07116](https://arxiv.org/abs/1906.07116).
- Integrable spaces modulo primes: V. Mitev, Y. Zhang, *SymBuild*, [arXiv:1809.05101](https://arxiv.org/abs/1809.05101)
  ([code](https://github.com/vladimirmitev/SymbolBuilding-development)).
- Coaction on multiple polylogarithms: A. B. Goncharov, [math/0208144](https://arxiv.org/abs/math/0208144) (the
  polygon formula); F. Brown, *On the decomposition of motivic multiple zeta values*,
  [arXiv:1102.1310](https://arxiv.org/abs/1102.1310); C. Duhr, *Hopf algebras, coproducts and symbols*,
  [arXiv:1203.0454](https://arxiv.org/abs/1203.0454); S. Abreu, R. Britto, C. Duhr, E. Gardi,
  [arXiv:1703.05064](https://arxiv.org/abs/1703.05064).
- Lifting symbols to functions in a fibration basis: the FiberSymbol algorithm of *PolyLogTools*
  (Duhr, Dulat, [arXiv:1904.07279](https://arxiv.org/abs/1904.07279), §8.5); linear reducibility and fibration bases:
  F. Brown, [arXiv:0804.1660](https://arxiv.org/abs/0804.1660); E. Panzer, *HyperInt*,
  [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).
- Steinmann relations for symbols: S. Caron-Huot, L. J. Dixon, A. McLeod, M. von Hippel, *Bootstrapping a five-loop
  amplitude using Steinmann relations*, [arXiv:1609.00669](https://arxiv.org/abs/1609.00669); cluster adjacency:
  J. Drummond, J. Foster, Ö. Gürdoğan, [arXiv:1710.10953](https://arxiv.org/abs/1710.10953).
- Exact bases by modular reconstruction: P. S. Wang, M. J. T. Guy, J. H. Davenport (rational reconstruction, 1982);
  the FLINT library ([flintlib.org](https://flintlib.org)).
- Related public code: *PolyLogTools*, C. Duhr, F. Dulat, [arXiv:1904.07279](https://arxiv.org/abs/1904.07279);
  *HyperInt*, E. Panzer, [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).

## Related functions

[`symbol_calculus.integrable_dimensions`](symbol_calculus.integrable_dimensions.md) · [`symbol_calculus.is_integrable`](symbol_calculus.is_integrable.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

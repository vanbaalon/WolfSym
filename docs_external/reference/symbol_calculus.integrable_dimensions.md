# symbol_calculus.integrable_dimensions

> `integrable_dimensions(letters, w)`  
> dimensions of the spaces of integrable symbols of weights 1…w over the letters.
>
> `integrable_dimensions(letters, w, first_entries)`  
> with the first entries restricted (e.g. physical thresholds).
>
> `integrable_dimensions(letters, w, ..., last_entries=L, steinmann=P, adjacency=Q)`  
> with final entries in L, no first two entries a ⊗ b for (a, b) in P, and no adjacent pair a ⊗ b anywhere for (a, b) in Q.

*Module:* `wolfsymb.symbol_calculus`

## Details

- H_1 is spanned by the allowed first entries; H_k is the kernel of the integrability condition on the last two entries of H_(k−1) ⊗ A (as in SymBuild), computed modulo 62-bit primes with FLINT; two primes and point sets must agree.
- Steinmann and adjacency pairs set coefficients to zero in the given letter basis, so they depend on that basis (for the hexagon, use a = u/(vw) rather than u). Because H_k ⊂ H_(k−1) ⊗ A, a Steinmann condition on the first two entries holds for every coproduct component. The final-entry condition applies at each reported weight and is not inherited by lower weights.
- Letters may be any multiplicatively independent rational functions (e.g. the hexagon alphabet in y variables).

## Examples

### Basic examples

```python
integrable_dimensions([x, 1 - x, y, 1 - y, x + y, 1 - x - y], 3)
```
```text
= [6, 27, 109]
```

### Scope

```python
yu, yv, yw = symbols('yu yv yw')
u = yu*(1 - yv)*(1 - yw)/((1 - yu*yv)*(1 - yu*yw))
v = yv*(1 - yw)*(1 - yu)/((1 - yv*yw)*(1 - yv*yu))
w = yw*(1 - yu)*(1 - yv)/((1 - yw*yu)*(1 - yw*yv))
# the hexagon alphabet: 3, 9, 26 (Dixon et al.)
integrable_dimensions([u, v, w, 1 - u, 1 - v, 1 - w, yu, yv, yw], 3, [u, v, w])
```
```text
= [3, 9, 26]
```

```python
# Steinmann and extended Steinmann in the letters a = u/(vw), m_u = (1 - u)/u, y_u (cyclic)
a, b, c = u/(v*w), v/(w*u), w/(u*v)
L = [a, b, c, (1 - u)/u, (1 - v)/v, (1 - w)/w, yu, yv, yw]
P = [(p, q) for p in (a, b, c) for q in (a, b, c) if p is not q]
integrable_dimensions(L, 4, [a, b, c], steinmann=P), integrable_dimensions(L, 4, [a, b, c], adjacency=P)
```
```text
= ([3, 6, 13, 29], [3, 6, 13, 26])
```

```python
# final-entry condition: one-variable words ending in x
integrable_dimensions([x, 1 - x], 3, last_entries=[x])
```
```text
= [1, 2, 4]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `last_entries` |  | `None` |  |
| `steinmann` |  | `None` |  |
| `adjacency` |  | `None` |  |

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

[`symbol_calculus.integrability_failures`](symbol_calculus.integrability_failures.md) · [`symbol_calculus.integrable_basis`](symbol_calculus.integrable_basis.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

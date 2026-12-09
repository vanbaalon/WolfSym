# symbol_calculus.lift_symbol

> `lift_symbol(s, [x1, x2, ...])`  
> a function whose symbol is s, as a polynomial in mpl(x, a1, …, an) = G(a1, …, an; x) in the fibration basis of the variable order.

*Module:* `wolfsymb.symbol_calculus`

## Details

- The part of the symbol with last entry l = p·(x1 − a) lifts to ∫_0^x1 F_l dt/(t − a), which prepends a to the G word of F_l (lifted recursively); the remainder must be independent of x1 and is lifted in x2, and so on. This is the FiberSymbol algorithm of PolyLogTools.
- Every letter must be linear in the current variable once the others are fixed (a linearly reducible alphabet); otherwise the call is refused, and another variable order may work.
- The lift is unique only modulo functions with vanishing symbol: MZVs and π times lower-weight functions (for Li3(1 − x) the difference is ζ3 + ζ2 log(1 − x)). Fix these from the coproduct or from boundary values.
- G words with letters 0, ±1 in a single variable come back as hpl.

## Examples

### Basic examples

```python
lift_symbol(symbol_of(polyLog(2, x)), [x])
```
```text
= hpl(x, 0, 1)
```

```python
lift_symbol(symbol_of(polyLog(2, x*y)), [x, y])
```
```text
= -mpl(x, 0, 1 / y)
```

### Scope

```python
s = symbol_of(polyLog(2, x/(1 - y)) * log(y) + polyLog(3, 1 - x - y))
F = lift_symbol(s, [x, y])
F, symbol_of(F) == s
```
```text
= (hpl(y, 1, 0) * mpl(x, 1 - y) - log(y) * mpl(x, 0, 1 - y) - log(y) * mpl(x, 1 - y, 1 - y) - hpl(y, 1, 1, 0) - mpl(x, 1 - y, 1 - y, -y), True)
```

```python
# lift a bootstrap basis
B = integrable_basis([x, 1 - x, y, 1 - y, x + y, 1 - x - y], 2)
lift_symbol(B[0], [x, y])
```
```text
= log(x)^2 / 2
```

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

[`symbol_calculus.symbol_of`](symbol_calculus.symbol_of.md) · [`symbol_calculus.integrable_basis`](symbol_calculus.integrable_basis.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

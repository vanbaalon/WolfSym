# symbol_calculus.coaction

> `coaction(f)`  
> Goncharov's coaction Δ(f) = Σ c CT(f1, f2) of a polynomial in multiple polylogarithms.
>
> `coaction(f, k)`  
> the component Δ_(n−k, k): second entries of weight k (k = 1 gives the last entries as functions, k = 0 gives f ⊗ 1).

*Module:* `wolfsymb.symbol_calculus`

## Details

- Δ I(a0; a1…an; a(n+1)) = Σ over subsets {i1 < … < ik} of I(a0; a_i1…a_ik; a(n+1)) ⊗ Π_p I(a_ip; a_(ip+1)…; a_i(p+1)). The iterated integrals are rewritten as G functions by path composition through 0 and path reversal.
- The second entry is taken modulo iπ: π and even zeta values there vanish. Δ(log z) = log z ⊗ 1 + 1 ⊗ log z, Δ(π) = π ⊗ 1, Δ(ζ(2k+1)) = ζ ⊗ 1 + 1 ⊗ ζ.
- Endpoint divergences are shuffle-regularised (G(z; z) = 0, G(w; 0) = 0), consistent with the symbol: applying symbol_of to both entries of any component gives back the symbol of f.

## Examples

### Basic examples

```python
coaction(polyLog(3, x), 1)
```
```text
= CT(hpl(x, 0, 1), log(x))
```

```python
coaction(polyLog(3, x), 2)
```
```text
= -CT(log(1 - x), log(x)^2) / 2
```

```python
coaction(mpl(x, a, b))
```
```text
= CT(1, mpl(x, a, b)) + CT(mpl(x, a), mpl(a, b)) + CT(mpl(x, a, b), 1) - CT(mpl(x, b), mpl(b, a)) + CT(mpl(x, b), mpl(x, a))
```

### Scope

```python
# beyond the symbol: the π² term survives in the first entry
coaction(pi**2 * log(x) + polyLog(3, x), 1)
```
```text
= CT(hpl(x, 0, 1), log(x)) + CT(pi^2, log(x))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `right_weight` |  | `None` | right_weight=k keeps the component Δ_(n−k, k) (k = 1: last entries as functions; k = 0: f ⊗ 1). |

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

[`symbol_calculus.symbol_of`](symbol_calculus.symbol_of.md) · [`symbol_calculus.last_entries`](symbol_calculus.last_entries.md) · [`symbol_calculus.lift_symbol`](symbol_calculus.lift_symbol.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

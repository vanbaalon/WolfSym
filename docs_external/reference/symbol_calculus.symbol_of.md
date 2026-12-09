# symbol_calculus.symbol_of

> `symbol_of(e)`  
> the symbol of e as Σ c SB(l1, …, ln): log, polyLog(n, x), mpl(y, a1, …) = G(a1, …; y), hpl(x, a1, …), their products and sums.
>
> `symbol_of(e, keep_constants=True)`  
> keeps rational constants as prime letters (as PolyLogTools does).

*Module:* `wolfsymb.symbol_calculus`

## Details

- Conventions of Duhr: the first entry carries branch cuts, the last the derivative (dF = Σ F_a dlog a gives S(F) = Σ S(F_a) ⊗ a). Entries are factored into irreducible letters with a normalised sign; torsion (±1) and, by default, rational constants are dropped; the symbol of an MZV or π is 0.
- Goncharov's G via dI(a0; a1…an; a_{n+1}) = Σ_i I(…â_i…)[dlog(a_{i+1} − a_i) − dlog(a_{i−1} − a_i)], dlog 0 dropped (shuffle regularisation).

## Examples

### Basic examples

```python
symbol_of(polyLog(2, 1 - x))
```
```text
= -SB(x, 1 - x)
```

```python
symbol_of(log(x) * log(1 - x))
```
```text
= SB(x, 1 - x) + SB(1 - x, x)
```

```python
symbol_of(mpl(z, 0, 1, x))
```
```text
= SB(x, z, 1 - x) - SB(x, x, 1 - x) + SB(x, 1 - x, z) - SB(x, 1 - z, z) + SB(x - z, x, 1 - x) - SB(x - z, z, 1 - x) - SB(x - z, 1 - x, z) + SB(x - z, 1 - z, z) - SB(1 - z, x, z) - SB(1 - z, z, x) + SB(1 - z, z, 1 - x) + SB(1 - z, 1 - x, z)
```

### Scope

```python
# Abel's identity has zero symbol
symbol_of(polyLog(2, x/(1 - y)) + polyLog(2, y/(1 - x)) - polyLog(2, x*y/((1 - x)*(1 - y))) - polyLog(2, x) - polyLog(2, y) - log(1 - x)*log(1 - y))
```
```text
= 0
```

### Options

```python
symbol_of(log(2) * log(x), keep_constants=True)
```
```text
= SB(2, x) + SB(x, 2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `keep_constants` | bool | `False` | The symbol of e (log, polyLog, mpl = Goncharov G, hpl, products and sums): sum c SB(l1, ..., ln). keep_constants=True keeps rational constants as prime letters (as PolyLogTools does). |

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

[`symbol_calculus.integrability_failures`](symbol_calculus.integrability_failures.md) · [`symbol_calculus.symbol_derivative`](symbol_calculus.symbol_derivative.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

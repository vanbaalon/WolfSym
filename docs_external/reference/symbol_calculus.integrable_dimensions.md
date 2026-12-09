# symbol_calculus.integrable_dimensions

> `integrable_dimensions(letters, w)`  
> dimensions of the spaces of integrable symbols of weights 1…w over the letters.
>
> `integrable_dimensions(letters, w, first_entries)`  
> with the first entries restricted (e.g. physical thresholds).

*Module:* `wolfsymb.symbol_calculus`

## Details

- H_1 is spanned by the allowed first entries; H_k is the kernel of the integrability condition on the last two entries of H_(k−1) ⊗ A (as in SymBuild), computed modulo 62-bit primes with FLINT; two primes and point sets must agree.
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
- Related public code: *PolyLogTools*, C. Duhr, F. Dulat, [arXiv:1904.07279](https://arxiv.org/abs/1904.07279);
  *HyperInt*, E. Panzer, [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).

## Related functions

[`symbol_calculus.integrability_failures`](symbol_calculus.integrability_failures.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

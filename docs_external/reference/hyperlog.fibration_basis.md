# hyperlog.fibration_basis

> `fibration_basis(expr, variables)`  
> logs, G (mpl), hpl and polyLog of rational functions as Σ c Π_k mpl(variables[k], w_k) with the letters of w_k free of variables[0..k] (PolyLogTools' ToFibrationBasis, exact).

*Module:* `wolfsymb.hyperlog`

## Details

- G(s1, …, sn; e) = Reg_{x→∞} G(Φ(w); x) through x ↦ x/(e − x), Φ(ω_s) = ω_{s/(e−s)} − ω_{−1}, after the trailing zeros are shuffled out; then the same rewriting as in hyperint. primitive and g_series give primitives and expansions at 0 of Σ R(x) G(w; x).

## Examples

### Basic examples

```python
fibration_basis(parse('polyLog(2, -x/y)'), [y, x])
```
```text
= log(x) * log(y) - pi^2 / 6 - log(x)^2 / 2 - log(y)^2 / 2 + mpl(y, 0, -x)
```

```python
fibration_basis(parse('log(x + y)'), [x, y])
```
```text
= log(y) + mpl(x, -y)
```

```python
primitive(parse('log(x)/(x + 1)^2'), x)
```
```text
= log(x) - log(x + 1) - log(x) / (x + 1)
```

## Algorithms and credits

- Graph polynomials and parametric Feynman integrals: C. Bogner, S. Weinzierl, *Feynman graph polynomials*,
  [arXiv:1002.3458](https://arxiv.org/abs/1002.3458); spanning forest polynomials: F. Brown, K. Yeats,
  [arXiv:0910.5429](https://arxiv.org/abs/0910.5429).
- Functionality and conventions (Euclidean φ, edge lists) after *HyperInt*: E. Panzer, *Algorithms for the symbolic
  integration of hyperlogarithms with applications to Feynman integrals*, Comput. Phys. Commun. 188 (2015) 148,
  [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).
- Polynomial reduction and linear reducibility: F. Brown, *The massless higher-loop two-point function*,
  [arXiv:0804.1660](https://arxiv.org/abs/0804.1660); *On the periods of some Feynman integrals*,
  [arXiv:0910.0114](https://arxiv.org/abs/0910.0114) (the Fubini reduction and compatibility graphs).

## Related functions

[`hyperlog.hyperint`](hyperlog.hyperint.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

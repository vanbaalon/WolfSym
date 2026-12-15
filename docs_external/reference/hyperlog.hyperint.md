# hyperlog.hyperint

> `hyperint(expr, variables, keep=(), allow_divergent=False, order='given')`  
> ∫_0^∞ … ∫_0^∞ expr d(variables[0]) … by hyperlogarithms (HyperInt's algorithm), the result in the fibration basis of keep (a number when keep is empty); a variable given as (x, 0, 1) is integrated over (0, 1).

*Module:* `wolfsymb.hyperlog`

## Details

- Each step: the integrand is Σ R(z) Π_k G(w_k; z_k) in the fibration basis of the remaining variables; partial fractions in z, a primitive (G(τ, w; z) for simple poles, by parts otherwise), and Reg_{z→∞} − Reg_{z→0} (expansions at ∞ through z ↦ 1/z). The constants Reg_{x→∞} G(u; x) are rewritten in the next variables by their derivative (Panzer eq. (2.27)) with the boundary value from rescaling and the decomposition by vanishing degree (§2.5); numbers become MZVs through x = y/(1 − y).
- Divergent terms must cancel (E_DIVERGENT otherwise, or allow_divergent for the regularised value). A non-linear polynomial gives E_NOT_LINEARLY_REDUCIBLE when it survives in the total: order='auto' then tries the other linearly reducible orders.
- Letters on (0, ∞) that appear in between are passed above, by splitting the path there (Panzer, Lemma 2.18); the iπ terms must cancel (E_CONTOUR otherwise, as for an input with a branch point at positive arguments). With a kept variable y and a letter s > 0 in the result, read it at y + i0 for y > s.
- Feynman periods: the kite 1/(ψφ) gives 6ζ(3), the wheels with three and four spokes 1/ψ² give 6ζ(3) and 20ζ(5).

## Examples

### Basic examples

```python
hyperint(parse('log(1+x)/(x*(1+x))'), [x])
```
```text
= pi^2 / 6
```

```python
hyperint(1/((1 + x)*(x + y)), [x], keep=[y])
```
```text
= log(y) / (y - 1)
```

```python
hyperint(1/((1 + x)*(1 + y)*(1 + x + y)), [x, y])
```
```text
= pi^2 / 6
```

### Options

```python
hyperint(parse('1/(x*(1+x))'), [x], allow_divergent=True)
```
```text
= 0
```

```python
hyperint(1/((1 + x)*(1 + y)*(1 + x + y)), [x, y], order='auto', max_orders=5)
```
```text
= pi^2 / 6
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `keep` |  | `'()'` |  |
| `allow_divergent` | bool | `False` |  |
| `order` | str | `'given'` | order="auto": if the given order fails (not linearly reducible), the linearly reducible orders of the polynomials of expr (wolfsymb.feynman_graph.linear_reducible_orders) are tried in turn, at most max_orders of them. |
| `max_orders` | int | `200` |  |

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

[`hyperlog.fibration_basis`](hyperlog.fibration_basis.md) · [`feynman_graph.polynomial_reduction`](feynman_graph.polynomial_reduction.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

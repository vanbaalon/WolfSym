# hyperlog.hyperint_eps

> `hyperint_eps(expr, variables, eps='eps', eps_order=0, keep=(), order='auto')`  
> ∫ over (0, ∞)^n of a sum of products of powers P_i(x)^(a_i + b_i ε) with integer a_i, as a Laurent series through ε^eps_order.

*Module:* `wolfsymb.hyperlog`

## Details

- find_divergences lists the scalings x_j → λ^(s_j) x_j, s ∈ {−1, 0, 1}^n, of degree ω ≤ 0 at ε = 0; dimreg removes them by the partial integration ∫f = −(1/ω) ∫ Σ_i (a_i + b_i ε)(E P_i − m_i P_i)/P_i f, which raises the degree by one (Panzer, arXiv:1401.4361). The convergent remainders are expanded in ε and integrated with hyperint.
- A divergence that ε does not regulate is an error (E_DIVERGENT).

## Examples

### Basic examples

```python
hyperint_eps(parse('x^(eps-1)*(1+x)^(-1-2*eps)'), [x], eps_order=2)
```
```text
= 1 / eps - pi^2 * eps / 6 + 2 * eps^2 * zeta(3) + O(eps^3)
```

```python
find_divergences(parse('x^(eps-1)*y^eps*(1+x+y)^(-2-3*eps)'), [x, y])
```
```text
= [({'x': 1}, eps)]
```

```python
dimreg(parse('x^(eps-1)*(1+x)^(-1-2*eps)'), [x])
```
```text
= [(1 / eps, x^(eps - 1) * (2 * eps * x + x) * (x + 1)^(-2 * eps - 2))]
```

### Options

```python
hyperint_eps(parse('x^(e-1)*(y+x)^(-1-2*e)'), [x], eps='e', keep=[y], order='auto', max_orders=5)
```
```text
= 1 / (e * y) - log(y) / y + O(e)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `eps` |  | `'eps'` |  |
| `eps_order` | int | `0` |  |
| `keep` |  | `'()'` |  |
| `order` | str | `'auto'` | int_(0,oo)^n expr as a Laurent series in eps through eps^eps_order, expr a sum of products of powers P_i(x)^(a_i + b_i eps) with integer a_i, times any factors free of the variables (gamma functions, ...). Divergences are removed with dimreg, the convergent integrands expanded in eps and integrated with hyperint. order="auto" looks for a linearly reducible order of the variables; "given" keeps theirs. |
| `max_orders` | int | `50` |  |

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
- Removal of divergences by partial integration: E. Panzer, JHEP 03 (2014) 071,
  [arXiv:1401.4361](https://arxiv.org/abs/1401.4361) (HyperInt's findDivergences, dimregPartial).

## Related functions

[`hyperlog.hyperint`](hyperlog.hyperint.md) · [`feynman_graph.feynman_integral`](feynman_graph.feynman_integral.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

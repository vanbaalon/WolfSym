# feynman_graph.feynman_integral

> `feynman_integral(edges, momenta=None, kinematics=None, masses=None, powers=None, dim='4 - 2*eps', eps='eps', eps_order=0, normalization='exp(L*eps*EulerGamma)', keep=None)`  
> the ε-expansion of the Euclidean integral ∏_l ∫ d^D k_l/π^(D/2) ∏_e (q_e² + m_e²)^(−ν_e) of a linearly reducible graph, times the normalisation (L loops).

*Module:* `wolfsymb.feynman_graph`

## Details

- feynman_parametric gives the representation Γ(ω)/∏Γ(ν_e) ∫ ∏x_e^(ν_e − 1) ψ^(ω − D/2) φ^(−ω), ω = Σν − L D/2; one Schwinger parameter is set to 1 (Cheng–Wu), the rest is hyperlog.hyperint_eps.
- The symbols of the kinematics are positive and the result is in their fibration basis.

## Examples

### Basic examples

```python
feynman_integral([(1, 2), (1, 2)], momenta={1: 'p', 2: '-p'}, kinematics={'p^2': 1}, eps_order=1)
```
```text
= 1 / eps + 2 + eps * (4 - pi^2 / 12) + O(eps^2)
```

```python
feynman_integral([(1, 2), (2, 3), (3, 1)], momenta={1: 'p1', 2: 'p2', 3: '-p1-p2'}, kinematics={'p1^2': 0, 'p2^2': 0, 'p1*p2': 's/2'})
```
```text
= 1 / (eps^2 * s) - log(s) / (eps * s) + (log(s)^2 / 2 - pi^2 / 12) / s + O(eps)
```

### Options

```python
feynman_integral([(1, 2), (1, 2)], momenta={1: 'p', 2: '-p'}, kinematics={'p^2': 's'}, masses=['m', '0'], keep=None)
```
```text
= 1 / eps + (m^2 * log(m^2) - m^2 * log(s) - m^2 * mpl(m^2, -s) - s * log(s) - s * mpl(m^2, -s) + 2 * s) / s + O(eps)
```

```python
feynman_integral([(1, 2), (1, 2)], momenta={1: 'p', 2: '-p'}, kinematics={'p^2': 1}, powers=[2, 1], dim='6 - 2*e', eps='e', normalization='1')
```
```text
= 1 / (2 * e) + (1 - EulerGamma / 2) + O(e)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `momenta` |  | `None` | >>> feynman_integral([(1, 2), (1, 2)], momenta={1: "p", 2: "-p"}, kinematics={"p^2": 1}) # 1/eps + 2 + O(eps) |
| `kinematics` |  | `None` | >>> feynman_integral([(1, 2), (1, 2)], momenta={1: "p", 2: "-p"}, kinematics={"p^2": 1}) # 1/eps + 2 + O(eps) |
| `masses` |  | `None` |  |
| `powers` |  | `None` |  |
| `dim` |  | `'4 - 2*eps'` |  |
| `eps` |  | `'eps'` |  |
| `eps_order` | int | `0` |  |
| `normalization` |  | `'exp(L*eps*EulerGamma)'` |  |
| `keep` |  | `None` |  |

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

[`hyperlog.hyperint_eps`](hyperlog.hyperint_eps.md) · [`feynman_graph.graph_polynomial`](feynman_graph.graph_polynomial.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

# feynman_graph.graph_polynomial

> `graph_polynomial(edges, x=None)`  
> the first Symanzik polynomial ψ = Σ over spanning trees T of Π_(e ∉ T) x_e, for edges (u, v) with vertices from 1.

*Module:* `wolfsymb.feynman_graph`

## Details

- second_polynomial gives φ (Euclidean signs, external momenta at vertices, kinematics as a map of products, masses per edge); forest_polynomial the spanning forest polynomials Φ^P.

## Examples

### Basic examples

```python
graph_polynomial(box)
```
```text
= x1 + x2 + x3 + x4
```

```python
second_polynomial(box, momenta={1: 'p1', 2: 'p2', 3: 'p3', 4: '-p1-p2-p3'}, kinematics={'p1^2': 0, 'p2^2': 0, 'p3^2': 0, 'p1*p2': 's/2', 'p2*p3': 't/2', 'p1*p3': '-(s+t)/2'})
```
```text
= s * x2 * x4 + t * x1 * x3
```

```python
forest_polynomial(box, [[1], [3]])
```
```text
= x1 * x3 + x1 * x4 + x2 * x3 + x2 * x4
```

### Options

```python
graph_polynomial([(1, 2), (2, 3), (3, 1)], x=['a', 'b', 'c'])
```
```text
= a + b + c
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` |  |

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

[`feynman_graph.polynomial_reduction`](feynman_graph.polynomial_reduction.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

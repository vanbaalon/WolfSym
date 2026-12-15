# feynman_graph.polynomial_reduction

> `polynomial_reduction(polys, variables, fubini=True, max_size=-1)`  
> Brown's polynomial reduction: for each set of eliminated variables the reduced polynomials (None when no variable can be eliminated linearly); linear_reducible_orders lists integration orders in which every step is linear.

*Module:* `wolfsymb.feynman_graph`

## Details

- S_[x] = irreducible factors of {f^x, f_x, f^x g_x − f_x g^x}, f = f^x x + f_x, for S linear in x; the Fubini reduction intersects S_I over the last variable eliminated.

## Examples

### Basic examples

```python
polynomial_reduction(['1 + x1 + x2', '1 + x1 + x1*x2'], ['x1', 'x2'])
```
```text
= {(): [x1 * x2 + x1 + 1, x1 + x2 + 1], (x1,): [x2, x2 + 1, x2 + 2], (x2,): [x1, x1 + 1, x1 - 1], (x1, x2): []}
```

```python
linear_reducible_orders([graph_polynomial(box)], ['x1', 'x2', 'x3'], 0)
```
```text
= [[x1, x2, x3], [x1, x3, x2], [x2, x1, x3], [x2, x3, x1], [x3, x1, x2], [x3, x2, x1]]
```

### Options

```python
polynomial_reduction(['x + y + 1', 'x*y + x + y'], ['x', 'y'], fubini=False)
```
```text
= {(): [x * y + x + y, x + y + 1], (x,): [y, y + 1, y^2 + y + 1], (x, y): None}
```

```python
polynomial_reduction(['x + y + 1', 'x*y + x + y'], ['x', 'y'], max_size=1)
```
```text
= {(): [x * y + x + y, x + y + 1], (x,): [y, y + 1, y^2 + y + 1], (y,): [x, x + 1, x^2 + x + 1]}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `fubini` | bool | `True` | fubini=True: every subset (up to max_size), the Fubini intersection over the last variable; fubini=False: the prefixes of `variables` in that order. |
| `max_size` | int | `-1` |  |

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

[`feynman_graph.graph_polynomial`](feynman_graph.graph_polynomial.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

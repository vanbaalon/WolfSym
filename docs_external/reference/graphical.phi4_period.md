# graphical.phi4_period

> `phi4_period(edges)`  
> the period of a primitive φ⁴ graph or of its 4-regular completion; a graph with a vertex of more than four edges is used as it is (it must have 2(V − 1) edges).

*Module:* `wolfsymb.graphical`

## Details

- The choices of 0, 1, ∞ and z in the completed graph are tried until the graphical function is constructible; the last vertex is integrated with ∫ d²z/π.

## Examples

### Basic examples

```python
phi4_period([(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)])
```
```text
= 6 * zeta(3)
```

```python
phi4_period([(i, (i + k) % 7) for i in range(7) for k in (1, 2)])
```
```text
= 441 * zeta(7) / 8
```

## Algorithms and credits

- Graphical functions: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445) (implemented in his
  HyperlogProcedures); periods of φ⁴ theory and completion: O. Schnetz, [arXiv:0801.2856](https://arxiv.org/abs/0801.2856).

## Related functions

[`graphical.graphical_function`](graphical.graphical_function.md) · [`feynman_graph.graph_polynomial`](feynman_graph.graph_polynomial.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

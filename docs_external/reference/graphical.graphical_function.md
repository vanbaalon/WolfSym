# graphical.graphical_function

> `graphical_function(edges, z='z', zbar=None)`  
> the four-dimensional graphical function of a graph with external vertices 0, 1, z: edges 1/(x_u − x_v)², internal vertices integrated with d⁴x/π², (x_z)² = z z̄, (x_z − x_1)² = (z − 1)(z̄ − 1).

*Module:* `wolfsymb.graphical`

## Details

- External edges are factors, components joined only at external vertices multiply, the labels 0, 1, z may be permuted (z → 1/z, z/(z − 1)), and an edge at z is appended by solving ∂∂̄[(z − z̄) f] = −(z − z̄) f_old: the antisymmetric single-valued double primitive without pure poles at 0, 1 or growth at infinity (graphical_append).
- A graph not reached by these steps, or needing a primitive with a pole at z = z̄, raises E_NOT_CONSTRUCTIBLE; a divergent one E_DIVERGENT.

## Examples

### Basic examples

```python
graphical_function([('v', '0'), ('v', '1'), ('v', 'z')], zbar='zb')
```
```text
= svmpl(z, 1, 0) / (z - zb) - svmpl(z, 0, 1) / (z - zb)
```

```python
graphical_function([('a', '0'), ('a', '1'), ('a', 'b'), ('b', '0'), ('b', 'z')], z='z', zbar='zb')
```
```text
= svmpl(z, 0, 0, 1, 0) / (z - zb) - svmpl(z, 0, 1, 0, 0) / (z - zb)
```

```python
graphical_append(parse('1/(z*zb*(z-1)*(zb-1))'), zbar='zb')
```
```text
= svmpl(z, 1, 0) / (z - zb) - svmpl(z, 0, 1) / (z - zb)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` |  | `'z'` |  |
| `zbar` |  | `None` |  |

## Algorithms and credits

- Graphical functions: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445) (implemented in his
  HyperlogProcedures); periods of φ⁴ theory and completion: O. Schnetz, [arXiv:0801.2856](https://arxiv.org/abs/0801.2856).

## Related functions

[`graphical.phi4_period`](graphical.phi4_period.md) · [`sv_mpl.sv_integrate`](sv_mpl.sv_integrate.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

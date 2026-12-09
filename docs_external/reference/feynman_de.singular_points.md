# feynman_de.singular_points

> `singular_points(A, x)`  
> [(point or 'infinity', Poincaré rank, residue matrix)] for the finite poles (rational in the parameters) and infinity.

*Module:* `wolfsymb.feynman_de`

## Examples

### Basic examples

```python
singular_points(box, x)
```
```text
= [(0, 0, [[-eps, 0, 0], [0, 0, 0], [-2 * eps, 0, -eps]]), (-1, 0, [[0, 0, 0], [0, 0, 0], [2 * eps, 2 * eps, eps]]), ('infinity', 0, [[eps, 0, 0], [0, 0, 0], [0, -2 * eps, 0]])]
```

## Related functions

[`feynman_de.is_fuchsian`](feynman_de.is_fuchsian.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

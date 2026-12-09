# feynman_de.is_fuchsian

> `is_fuchsian(A, x)`  
> whether every singular point, infinity included, is a simple pole.

*Module:* `wolfsymb.feynman_de`

## Examples

### Basic examples

```python
is_fuchsian(box, x)
```
```text
= True
```

```python
is_fuchsian([[eps/x, 0], [-1/x**2, eps/(x + 1)]], x)
```
```text
= False
```

## Related functions

[`feynman_de.singular_points`](feynman_de.singular_points.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

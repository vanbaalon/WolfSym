# geometry.diag

> `diag(a, b, ...)`  
> a diagonal matrix (list of rows).
>
> `matrix(row1, row2, ...)`  
> a matrix from rows.
>
> `inverse(m)`  
> the inverse matrix (Gauss-Jordan, entries in canonical rational form).

*Module:* `wolfsymb.geometry`

## Details

- Matrices are plain lists of rows of expressions, the form `Metric` accepts.
- `inverse` uses Gauss–Jordan elimination with every entry brought to canonical rational form; a singular matrix raises.

## Examples

### Basic examples

```python
diag(1, r**2)
```
```text
= [[1, 0], [0, r^2]]
```

```python
inverse(matrix([1, r], [r, 2]))
```
```text
= [[-2 / (r^2 - 2), r / (r^2 - 2)], [r / (r^2 - 2), -1 / (r^2 - 2)]]
```

## Related functions

[`Metric`](Metric.md)

## Guides

[Metrics in components](guide-geometry.md)

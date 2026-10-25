# transpose

> `transpose(m)`  
> the transposed matrix; rows of a rectangular matrix become columns.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Transpose[m]`. Works for rectangular matrices.

## Examples

### Basic examples

```ws
transpose({{1, 2}, {3, 4}})
transpose({{1, 2, 3}, {4, 5, 6}})
```
```text
{{1, 3}, {2, 4}}
{{1, 4}, {2, 5}, {3, 6}}
```

### Scope

```ws
m := {{a, b}, {c, d}}
dot(m, transpose(m))
```
```text
{{a^2 + b^2, a * c + b * d}, {a * c + b * d, c^2 + d^2}}
```

## Related functions

[`dot`](dot.md) · [`trace`](trace.md) · [`det`](det.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

# dot

> `dot(a, b, ...)`  
> the matrix, matrix-vector or vector (inner) product of lists, applied left to right.
>
> `dot(c, m)`  
> a scalar among lists multiplies.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Dot[a, b, ...]`. Matrices are lists of rows; a flat list is a vector, used as a row on the left and a column on the right, giving flat results (`dot(m, {1, 1})` is a list). Entries of the result are simplified. The product with a scalar multiplies entrywise.
- Dimensions are not checked: the shorter extent is silently used for vectors.

## Examples

### Basic examples

```ws
m := {{1, 2}, {3, 4}}
dot(m, m)
dot(m, {1, 1})
dot({1, 2}, {3, 4})
```
```text
{{7, 10}, {15, 22}}
{3, 7}
11
```

### Scope

```ws
dot({{1, 2}, {3, 4}}, {{a}, {b}})
dot(2, {{1, 2}, {3, 4}})
dot(m := {{1, 1}, {0, 1}}, m, m)
```
```text
{{a + 2 * b}, {3 * a + 4 * b}}
{{2, 4}, {6, 8}}
{{1, 3}, {0, 1}}
```

## Related functions

[`transpose`](transpose.md) · [`det`](det.md) · [`inverse`](inverse.md) · [`trace`](trace.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

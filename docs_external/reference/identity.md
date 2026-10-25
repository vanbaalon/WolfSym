# identity

> `identity(n)`  
> the n x n identity matrix as a list of rows.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `IdentityMatrix[n]`. Note that this is not Mathematica's `Identity` function: `identity(3)` is the 3 x 3 unit matrix and `identity` takes a size, not an expression.

## Examples

### Basic examples

```ws
identity(3)
```
```text
{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}
```

### Properties and relations

```ws
dimensions(identity(4))
M := {{1, 2}, {3, 4}}
dot(M, identity(2)) = M
```
```text
{4, 4}
[[1, 2], [3, 4]] = [[1, 2], [3, 4]]
```

## Related functions

[`dimensions`](dimensions.md) · [`arrayFlatten`](arrayFlatten.md) · [`constantArray`](constantArray.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

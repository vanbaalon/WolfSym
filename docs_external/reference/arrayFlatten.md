# arrayFlatten

> `arrayFlatten(blocks)`  
> the matrix assembled from a list of rows of matrix blocks.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ArrayFlatten[{{A, B}, {C, D}}]`. Each block is a matrix (a list of rows); the blocks of one row must have the same height, and the result has the rows of the blocks side by side.
- Difference from Mathematica: a scalar or zero block (`0` standing for a zero matrix) is not supported and raises `arrayFlatten: scalar blocks need a known width`; write the zero block with `constantArray(0, {r, c})`.

## Examples

### Basic examples

```ws
arrayFlatten({{{{1, 2}, {3, 4}}, {{5}, {6}}}})
```
```text
{{1, 2, 5}, {3, 4, 6}}
```

### Scope

```ws
arrayFlatten({{{{1, 2}, {3, 4}}, {{5}, {6}}}, {{{7, 8}}, {{9}}}})
```
```text
{{1, 2, 5}, {3, 4, 6}, {7, 8, 9}}
```

```ws
arrayFlatten({{identity(2), constantArray(0, {2, 1})}, {constantArray(0, {1, 2}), {{5}}}})
```
```text
{{1, 0, 0}, {0, 1, 0}, {0, 0, 5}}
```

### Properties and relations

```ws
dimensions(arrayFlatten({{identity(2), identity(2)}, {identity(2), identity(2)}}))
```
```text
{4, 4}
```

## Related functions

[`identity`](identity.md) · [`constantArray`](constantArray.md) · [`dimensions`](dimensions.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

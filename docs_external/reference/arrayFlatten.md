# arrayFlatten

> `arrayFlatten(blocks)`  
> the matrix assembled from a list of rows of matrix blocks.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ArrayFlatten[{{A, B}, {C, D}}]`. Each block is a matrix (a list of rows); the blocks of one row must have the same height, and the result has the rows of the blocks side by side.
- A scalar block c (such as `0` for a zero block) is filled with c to the size its block row and block column give, as in Mathematica; a row or column made only of scalars has no size and is an error.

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

```ws
arrayFlatten({{{{1, 0}, {0, 1}}, 5}, {0, {{1, 0}, {0, 1}}}})
```
```text
{{1, 0, 5, 5}, {0, 1, 5, 5}, {0, 0, 1, 0}, {0, 0, 0, 1}}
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

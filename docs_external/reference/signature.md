# signature

> `signature(perm)`  
> the sign (+1, -1 or 0) of a list of integers read as a permutation.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Signature[list]`. The list entries are integers; repeated entries give 0. The sign is that of the sorting permutation, so it works for any distinct integers (`{0, 2, 1}` and `{1, 3, 2}` are both -1). `epsilon(i, j, k)` is the same thing with the entries as arguments.

## Examples

### Basic examples

```ws
signature({2, 1, 3})
signature({3, 1, 2})
signature({1, 1, 2})
```
```text
-1
1
0
```

### Scope

```ws
signature({0, 2, 1})
epsilon(0, 2, 1)
```
```text
-1
-1
```

## Related functions

[`epsilon`](epsilon.md) · [`delta`](delta.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

# setPart

> `setPart(m, i, v)`  
> m with part i replaced by v, assigned back to m.
>
> `setPart(m, i, j, v)`  
> the same for part (i, j) of a matrix.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `m[[i, j]] = v`. The first argument must be a name; the result is stored in that name (it is a statement: it prints nothing). Indices are 1-based, negative ones count from the end, `All` selects every part and a list selects several.
- Note that `v[i]` indexing in scripts starts at 0, unlike `setPart`.

## Examples

### Basic examples

```ws
v := {10, 20, 30}
setPart(v, 2, 99)
v
setPart(v, -1, 0)
v
```
```text
{10, 99, 30}
{10, 99, 0}
```

### Matrices

```ws
m := {{1, 2}, {3, 4}}
setPart(m, 1, 2, 0)
m
setPart(m, 2, {7, 8})
m
```
```text
{{1, 0}, {3, 4}}
{{1, 0}, {7, 8}}
```

## Related functions

[`at`](at.md) · [`setCase`](setCase.md)

## Guides

[Scripts: the language](guide-script-language.md)

# clamp

> `clamp(x, lo, hi)`  
> x limited to the interval [lo, hi]: min(hi, max(lo, x)).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Clip[x, {lo, hi}]`; see `clip` for that spelling. For a number the result is the number; for a symbolic x the nested min/max expression is returned.

## Examples

### Basic examples

```ws
clamp(5, 0, 3)
clamp(-1, 0, 3)
```
```text
3
0
```

### Scope

```ws
clamp(2, 0, 3)
clamp(x, 0, 3)
```
```text
2
min(3, max(0, x))
```

## Related functions

[`clip`](clip.md) · [`minimum`](minimum.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

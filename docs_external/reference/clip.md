# clip

> `clip(x, {lo, hi})`  
> x limited to the interval [lo, hi] (Mathematica's argument layout).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Clip[x, {min, max}]`. The same as `clamp(x, lo, hi)`. Only the two-element bounds form is accepted (no replacement values `{lo, hi, vlo, vhi}`).

## Examples

### Basic examples

```ws
clip(5, {0, 3})
clip(2, {0, 3})
```
```text
3
2
```

### Scope

```ws
clip(-7, {-1, 1})
clip(y, {0, 1})
```
```text
-1
min(1, max(0, y))
```

## Related functions

[`clamp`](clamp.md) · [`minimum`](minimum.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

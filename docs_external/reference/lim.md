# lim

> `lim[x -> a](e)`  
> the limit of e as x approaches a (a may be inf).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Limit[e, x -> a]`. The variable is local and stays the symbol x even if x has a value. The result is `Indeterminate` when there is no limit, as for `1/x` at 0 (two-sided).

## Examples

### Basic examples

```ws
lim[x -> 0](sin(x)/x)
lim[x -> inf]((1 + 1/x)^x)
lim[x -> 0](1/x)
```
```text
1
exp(1)
Indeterminate
```

### Bound names

```ws
x := 2
lim[x -> 1]((x^2 - 1)/(x - 1))
```
```text
2
```

## Related functions

[`limit`](limit.md) · [`series`](series.md) · [`sum`](sum.md)

## Guides

[Scripts: the language](guide-script-language.md)

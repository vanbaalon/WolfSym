# expandNumerator

> `expandNumerator(e)`  
> e with the numerator of each rational part expanded, denominator kept as is.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ExpandNumerator[e]`. Applied inside lists, equations and other containers. The denominator is not expanded (compare `expand`).

## Examples

### Basic examples

```ws
expandNumerator((x + 1)^2/(x - 1)^2)
```
```text
(x^2 + 2 * x + 1) / (x^2 - 2 * x + 1)
```

### Scope

```ws
expandNumerator({(x + 1)^2/y, (a - b)^2})
```
```text
{(x^2 + 2 * x + 1) / y, a^2 - 2 * a * b + b^2}
```

## Related functions

[`expand`](expand.md) · [`numerator`](numerator.md) · [`denominator`](denominator.md) · [`together`](together.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

# headOf

> `headOf(e)`  
> the Mathematica head of e: Plus, Times, Power, List, Integer, Rational, SeriesData, ...

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Head[e]` for the values a script handles (sums, products, calls, lists, rules, series, associations, numbers, strings).

## Examples

### Basic examples

```ws
headOf(x + y)
headOf({1})
headOf(1/2)
headOf(sin(x))
```
```text
Plus
List
Rational
Sin
```

## Related functions

[`headQ`](headQ.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

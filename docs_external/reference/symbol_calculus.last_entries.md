# symbol_calculus.last_entries

> `last_entries(s)`  
> the {n−1, 1} coproduct: [(last letter, symbol of weight n − 1)].

*Module:* `wolfsymb.symbol_calculus`

## Examples

### Basic examples

```python
last_entries(symbol_of(polyLog(3, x) * log(y)))
```
```text
= [(y, -SB(1 - x, x, x)), (x, -SB(y, 1 - x, x) - SB(1 - x, x, y) - SB(1 - x, y, x))]
```

## Related functions

[`symbol_calculus.symbol_derivative`](symbol_calculus.symbol_derivative.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

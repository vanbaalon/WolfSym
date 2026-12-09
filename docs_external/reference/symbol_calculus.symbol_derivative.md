# symbol_calculus.symbol_derivative

> `symbol_derivative(s, x)`  
> the symbol of ∂F/∂x: Σ c (∂_x log l_n) SB(l1, …, l_(n−1)).

*Module:* `wolfsymb.symbol_calculus`

## Examples

### Basic examples

```python
symbol_derivative(symbol_of(polyLog(2, 1 - x)), x)
```
```text
= -SB(x) / (x - 1)
```

## Related functions

[`symbol_calculus.last_entries`](symbol_calculus.last_entries.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

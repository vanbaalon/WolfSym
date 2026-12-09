# symbol_calculus.SB

> `SB(l1, ..., ln)`  
> the tensor l1 ⊗ … ⊗ ln as an expression (entries are re-factored into letters by the other functions).

*Module:* `wolfsymb.symbol_calculus`

## Examples

### Basic examples

```python
SB(x, 1 - x) - 2 * SB(y, x)
```
```text
= SB(x, 1 - x) - 2 * SB(y, x)
```

## Related functions

[`symbol_calculus.symbol_of`](symbol_calculus.symbol_of.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

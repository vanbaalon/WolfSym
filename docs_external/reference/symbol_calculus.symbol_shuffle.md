# symbol_calculus.symbol_shuffle

> `symbol_shuffle(a, b)`  
> the shuffle product of two symbols (the symbol of a product).

*Module:* `wolfsymb.symbol_calculus`

## Examples

### Basic examples

```python
symbol_shuffle(SB(x), SB(y, z))
```
```text
= SB(x, y, z) + SB(y, x, z) + SB(y, z, x)
```

## Related functions

[`symbol_calculus.symbol_of`](symbol_calculus.symbol_of.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

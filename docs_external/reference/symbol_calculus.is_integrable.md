# symbol_calculus.is_integrable

> `is_integrable(s)`  
> whether the symbol satisfies the integrability condition at every adjacent pair.

*Module:* `wolfsymb.symbol_calculus`

## Examples

### Basic examples

```python
is_integrable(symbol_of(polyLog(2, x*y) * log(1 - y)))
```
```text
= True
```

## Related functions

[`symbol_calculus.integrability_failures`](symbol_calculus.integrability_failures.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

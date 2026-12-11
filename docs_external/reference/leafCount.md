# leafCount

> `leafCount(e)`  
> the number of atoms and heads of the FullForm of e.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `LeafCount[e]`, counted on the FullForm WolfSymb gives (1/2 is Rational[1, 2]: 3; -x is Times[-1, x]: 3), so it agrees with Mathematica for the same expression. Decimals are exact rationals in converted input, so `LeafCount[1.5 x]` is 5 (Mathematica: 3).

## Examples

### Basic examples

```ws
leafCount(1 + x)
leafCount(expand((a + b)^5))
```
```text
3
35
```

## Related functions

[`byteCount`](byteCount.md) · [`expressionSize`](expressionSize.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

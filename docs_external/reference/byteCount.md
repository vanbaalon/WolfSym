# byteCount

> `byteCount(e)`  
> the bytes of e in WolfSymb's binary form (serialize), a size measure.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ByteCount[e]` counts Mathematica's own memory layout and gives other numbers; use both to compare sizes within one system. Shared subexpressions are stored once.

## Examples

### Basic examples

```ws
byteCount(expand((a + b)^5))
```
```text
236
```

## Related functions

[`leafCount`](leafCount.md) · [`expressionSize`](expressionSize.md) · [`serialize`](serialize.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

# expressionSize

> `expressionSize(e)`  
> <|"LeafCount", "ByteCount", "TextLength"|>: three sizes of e, to watch intermediate swell.

*Module:* `wolfsymb.script`

## Details

- `TextLength` is the length of e's Mathematica InputForm. In Mathematica, through the package: `WolfSymb["ExpressionSize[e]"]`.

## Examples

### Basic examples

```ws
expressionSize(expand((a + b)^5))
```
```text
<|LeafCount -> 35, ByteCount -> 236, TextLength -> 55|>
```

## Related functions

[`leafCount`](leafCount.md) · [`byteCount`](byteCount.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

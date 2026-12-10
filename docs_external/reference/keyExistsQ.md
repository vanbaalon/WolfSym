# keyExistsQ

> `keyExistsQ(a, k)`  
> true when k is a key of a.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `KeyExistsQ[assoc, key]`.

## Examples

### Basic examples

```ws
a := association(x -> 1, y -> 2)
keyExistsQ(a, x)
keyExistsQ(a, z)
```
```text
true
false
```

## Related functions

[`lookup`](lookup.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

# keyValueMap

> `keyValueMap(f, a)`  
> the list {f(k1, v1), f(k2, v2), ...}.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `KeyValueMap[f, assoc]`; f takes two arguments.

## Examples

### Basic examples

```ws
a := association(x -> 1, y -> 2)
keyValueMap((k, v) |-> k^v, a)
```
```text
{x, y^2}
```

## Related functions

[`association`](association.md) · [`map`](map.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

# keyWrap

> `keyWrap(k)`  
> k as one key in lookup (Mathematica Key[k]); a list k is not a list of keys.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Key[k]`. Needed only for list keys such as exponent vectors from `coefficientRules`.

## Examples

### Basic examples

```ws
lookup(association({2, 0} -> 7), keyWrap({2, 0}), 0)
```
```text
7
```

## Related functions

[`lookup`](lookup.md) · [`coefficientRules`](coefficientRules.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

# lookup

> `lookup(a, key)`  
> the value of key in the association a (Missing["KeyAbsent", key] if absent).
>
> `lookup(a, key, default)`  
> default when the key is absent.
>
> `lookup(a, {k1, k2, ...}, default)`  
> the list of values of several keys.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Lookup[assoc, key, default]`. A list is read as several keys; wrap a list key as `keyWrap({1, 0})` (Mathematica `Key[{1, 0}]`). A list of rules is accepted in place of an association.

## Examples

### Basic examples

```ws
a := association(x -> 1, y -> 2)
lookup(a, x)
lookup(a, z, 0)
lookup(a, {x, z}, 0)
```
```text
1
0
{1, 0}
```

### Scope

```ws
lookup(association({1, 0} -> 3), keyWrap({1, 0}))
```
```text
3
```

## Related functions

[`association`](association.md) · [`keyWrap`](keyWrap.md) · [`keyExistsQ`](keyExistsQ.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

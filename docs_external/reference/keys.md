# keys

> `keys(a)`  
> the keys of an association (or of a list of rules), in order.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Keys[assoc]`.

## Examples

### Basic examples

```ws
a := association(x -> 1, y -> 2)
keys(a)
keys({p -> 1, q -> 2})
```
```text
{x, y}
{p, q}
```

## Related functions

[`values`](values.md) · [`association`](association.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

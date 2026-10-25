# members

> `members(C)`  
> the members (properties and methods) of a class, an object's class or a module.

*Module:* `wolfsymb.script`

## Details

- Fields are not included (see `fields`). For a module the exported names are listed in order.

## Examples

### Basic examples

```ws
Pair := class("Two numbers.", fields(a, b := 1), ratio := a / b, scaled(k) := k ratio)
members(Pair)
p := Pair(a := 1)
members(p)
```
```text
{ratio, scaled}
{ratio, scaled}
```

### Modules

```ws
mech := module("mech.ws")
members(mech)
```
```text
{T, helper, m}
```

## Related functions

[`class`](class.md) · [`fields`](fields.md) · [`module`](module.md)

## Guides

[Scripts: the language](guide-script-language.md)

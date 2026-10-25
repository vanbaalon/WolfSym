# export

> `export(a, b)`  
> in a module file, the names it exports when imported.

*Module:* `wolfsymb.script`

## Details

- Without `export` every top-level name is exported. Put it anywhere in the file; later exports replace earlier ones. Every exported name must be defined.

## Examples

### Basic examples

```ws
mechx := module("mechx.ws")
members(mechx)
mechx::T(3)
```
```text
{T, m}
9
```

### Compared with all names

```ws
mech := module("mech.ws")
members(mech)
```
```text
{T, helper, m}
```

mechx.ws ends with export(T, m), so helper is hidden; mech.ws has no export line.


## Related functions

[`module`](module.md) · [`import`](import.md)

## Guides

[Scripts: the language](guide-script-language.md)

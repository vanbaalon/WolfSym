# import

> `import("file.ws", T, E)`  
> binds the names T and E from the module here.
>
> `import("file.ws")`  
> binds every exported name.

*Module:* `wolfsymb.script`

## Details

- The module runs once; only the named exports are bound, and an imported function keeps its own dependencies (T below still uses the module's m = 2). Names that are not exported are an error.

## Examples

### Basic examples

```ws
import("mech.ws", T)
T(2)
m
```
```text
4
m
```

### All exports

```ws
import("consts.ws")
a
b
```
```text
1
2
```

## Related functions

[`module`](module.md) · [`export`](export.md)

## Guides

[Scripts: the language](guide-script-language.md)

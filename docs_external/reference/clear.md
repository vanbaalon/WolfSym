# clear

> `clear(x, f, ...)`  
> the names lose their values and definitions and are plain symbols again.

*Module:* `wolfsymb.script`

## Details

- Local names (see `block`) stay local: they become symbols in their scope. Arguments that are not names (Mathematica patterns such as "Global`*") are ignored.

## Examples

### Basic examples

```ws
x := 1
x + 1
clear(x)
x + 1
```
```text
2
x + 1
```

### Functions

```ws
f(y) := y^2
f(3)
clear(f)
f(3)
```
```text
9
f(3)
```

## Related functions

[`block`](block.md) · [`operators`](operators.md)

## Guides

[Scripts: the language](guide-script-language.md)

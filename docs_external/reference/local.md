# local

> `local(a, b := 1, ...)`  
> declares names local to the enclosing block, optionally with initial values.

*Module:* `wolfsymb.script`

## Details

- Only valid inside `block(...)`. A name without a value is a plain symbol there. Mathematica: the variable list `{a, b = 1}` of `Module`.

## Examples

### Basic examples

```ws
x := 10
block(local(x := 1), x + 1)
x
```
```text
2
10
```

### Symbolic local

```ws
block(local(y), y^2 + 1)
```
```text
y^2 + 1
```

## Related functions

[`block`](block.md) · [`dynamicBlock`](dynamicBlock.md)

## Guides

[Scripts: the language](guide-script-language.md)

# show

> `show(e, ...)`  
> prints the values, one per line, indented.

*Module:* `wolfsymb.script`

## Details

- The same as `print`; for an isolated function it is also how the definition with its imports is displayed.

## Examples

### Basic examples

```ws
g := 2
show(g, q > 0)
show({1, 2}, "text")
```
```text
    2
    0 < q
    {1, 2}
    text
```

### In a block

```ws
block(local(t := 3), show(t^2), t)
```
```text
    9
3
```

## Related functions

[`print`](print.md)

## Guides

[Scripts: the language](guide-script-language.md)

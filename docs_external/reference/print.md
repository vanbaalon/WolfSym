# print

> `print(e, ...)`  
> prints the values, one per line, indented.

*Module:* `wolfsymb.script`

## Details

- Strings print without quotes. A bare expression statement prints its value too; `print` is for intermediate output inside blocks, loops and functions. Identical to `show`.

## Examples

### Basic examples

```ws
print(x^2)
print("a note", {1, 2})
```
```text
    x^2
    a note
    {1, 2}
```

### In a loop

```ws
do[k : 1 .. 3](print(k^2))
```
```text
    1
    4
    9
```

## Related functions

[`show`](show.md) · [`do`](do.md)

## Guides

[Scripts: the language](guide-script-language.md)

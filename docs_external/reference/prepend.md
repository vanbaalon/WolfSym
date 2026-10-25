# prepend

> `prepend(list, x)`  
> list with x added as a first element.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Prepend[list, x]`. x becomes a single element even when it is a list.

## Examples

### Basic examples

```ws
prepend({1, 2}, 0)
```
```text
{0, 1, 2}
```

### Properties and relations

```ws
prepend({1, 2}, {0})
rest(prepend({a, b}, c)) = {a, b}
```
```text
{{0}, 1, 2}
[a, b] = [a, b]
```

## Related functions

[`append`](append.md) · [`join`](join.md) · [`rest`](rest.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

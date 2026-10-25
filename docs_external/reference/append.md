# append

> `append(list, x)`  
> list with x added as a last element.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Append[list, x]`. The list is not changed; x becomes one element even when it is a list (`append({1, 2}, {3, 4})` is `{1, 2, {3, 4}}`; use `join` to concatenate).

## Examples

### Basic examples

```ws
append({1, 2}, 3)
```
```text
{1, 2, 3}
```

### Properties and relations

```ws
append({1, 2}, {3, 4})
join({1, 2}, {3, 4})
last(append({a, b}, c))
```
```text
{1, 2, {3, 4}}
{1, 2, 3, 4}
c
```

## Related functions

[`prepend`](prepend.md) · [`join`](join.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

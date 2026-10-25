# drop

> `drop(list, n)`  
> list without its first n elements.
>
> `drop(list, -n)`  
> list without its last n elements.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Drop[list, n]` and `Drop[list, -n]`. Ranges `{m, n}` are not supported. Dropping more elements than there are gives `{}`.

## Examples

### Basic examples

```ws
drop({1, 2, 3, 4, 5}, 2)
drop({1, 2, 3, 4, 5}, -2)
```
```text
{3, 4, 5}
{1, 2, 3}
```

### Scope

```ws
drop({1, 2}, 5)
drop({1, 2, 3}, 0)
```
```text
{}
{1, 2, 3}
```

### Properties and relations

```ws
drop({1, 2, 3}, 1) = rest({1, 2, 3})
drop({1, 2, 3}, -1) = most({1, 2, 3})
```
```text
[2, 3] = [2, 3]
[1, 2] = [1, 2]
```

## Related functions

[`take`](take.md) · [`rest`](rest.md) · [`most`](most.md) · [`delete`](delete.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

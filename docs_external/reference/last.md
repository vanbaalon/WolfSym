# last

> `last(list)`  
> the last element of list (or the last term or factor of a sum or product).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Last[list]`. As for `first`, an empty list is the error `last: the list is empty` and a sum or product is read in canonical order (`last(a b)` is `b`).

## Examples

### Basic examples

```ws
last({7, 8, 9})
```
```text
9
```

### Scope

```ws
last(a b)
last({{1, 2}, {3}})
```
```text
b
{3}
```

### Properties and relations

```ws
last({7, 8, 9}) = part({7, 8, 9}, -1)
last(most({7, 8, 9}))
```
```text
9 = 9
8
```

## Related functions

[`first`](first.md) · [`most`](most.md) · [`part`](part.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

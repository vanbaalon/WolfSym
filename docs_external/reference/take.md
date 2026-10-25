# take

> `take(list, n)`  
> the first n elements of list.
>
> `take(list, -n)`  
> the last n elements of list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Take[list, n]` and `Take[list, -n]`. Ranges `{m, n}` are not supported. Difference: asking for more elements than the list has returns the whole list instead of an error.

## Examples

### Basic examples

```ws
take({1, 2, 3, 4, 5}, 2)
take({1, 2, 3, 4, 5}, -2)
```
```text
{1, 2}
{4, 5}
```

### Scope

```ws
take({1, 2}, 5)
take({1, 2, 3}, 0)
```
```text
{1, 2}
{}
```

### Properties and relations

```ws
join(take({1, 2, 3, 4, 5}, 2), drop({1, 2, 3, 4, 5}, 2))
```
```text
{1, 2, 3, 4, 5}
```

## Related functions

[`drop`](drop.md) · [`first`](first.md) · [`padRight`](padRight.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

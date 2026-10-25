# timesList

> `timesList(list)`  
> the product of the elements of list (1 for the empty list).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Times @@ list` (there is no `Times` list function by this name). Lists inside are multiplied elementwise (`timesList({{1, 2}, {3, 4}})` is `{3, 8}`).

## Examples

### Basic examples

```ws
timesList({1, 2, 3, 4})
timesList({a, b})
```
```text
24
a * b
```

### Scope

```ws
timesList({{1, 2}, {3, 4}})
timesList({})
```
```text
{3, 8}
1
```

### Properties and relations

```ws
timesList(range(5))
timesList({2, 3, 4}) = applyList((a, b, c) |-> a b c, {2, 3, 4})
```
```text
120
24 = 24
```

## Related functions

[`total`](total.md) · [`applyList`](applyList.md) · [`fold`](fold.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

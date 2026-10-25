# sort

> `sort(list)`  
> list in canonical order: numbers by value, then everything else by printed form.
>
> `sort(list, order)`  
> list sorted so that order(a, b) is true when a comes before b.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Sort[list]` and `Sort[list, p]`. The default order puts numbers (including `pi` and fractions) first by their numerical value, then the rest by their printed text; lists compare by their text, so `{{2, 1}, {1, 5}, {1, 2}}` sorts to `{{1, 2}, {1, 5}, {2, 1}}`. This differs in detail from Mathematica's canonical order for mixed symbolic data.
- The ordering function is a two-argument predicate returning true or false; a comparison body needs parentheses, `(a, b) |-> (a > b)`. The sort is stable.

## Examples

### Basic examples

```ws
sort({3, 1, 2})
sort({b, a, c})
```
```text
{1, 2, 3}
{a, b, c}
```

### Scope

```ws
sort({pi, 3, 1/2, 2})
sort({x, 2, y, 1})
sort({{2, 1}, {1, 5}, {1, 2}})
```
```text
{1/2, 2, 3, pi}
{1, 2, x, y}
{{1, 2}, {1, 5}, {2, 1}}
```

```ws
sort({3, 1, 2}, (a, b) |-> (a > b))
sort({3, 1, 2}, (a, b) |-> (a < b))
```
```text
{3, 2, 1}
{1, 2, 3}
```

### Properties and relations

```ws
reverse(sort({3, 1, 2})) = sort({3, 1, 2}, (a, b) |-> (a > b))
first(sort({5, 2, 8}))
```
```text
[3, 2, 1] = [3, 2, 1]
2
```

## Related functions

[`reverse`](reverse.md) · [`union`](union.md) · [`deleteDuplicates`](deleteDuplicates.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

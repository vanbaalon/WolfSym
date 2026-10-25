# join

> `join(l1, l2, ...)`  
> the concatenation of the lists (any number, including none empty).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Join[l1, l2, ...]`. Only the top level is joined; the arguments must be lists (or sums and products, which are read as lists of their terms: `join(a + b, {1})` is `{a, b, 1}`). A scalar argument is an error, unlike `append`.

## Examples

### Basic examples

```ws
join({1, 2}, {3}, {}, {4, 5})
```
```text
{1, 2, 3, 4, 5}
```

### Properties and relations

```ws
join({1, 2}, {{3, 4}})
length(join({1, 2, 3}, {4, 5}))
drop(join({1, 2}, {3}), 1)
```
```text
{1, 2, {3, 4}}
5
{2, 3}
```

## Related functions

[`append`](append.md) · [`prepend`](prepend.md) · [`flatten`](flatten.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

# flatten

> `flatten(list)`  
> list with all nested lists spliced into one flat list.
>
> `flatten(list, n)`  
> list flattened to at most n levels.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Flatten[list]` and `Flatten[list, n]`. `flatten(list, 1)` removes one level of nesting; `flatten(list, 0)` leaves it alone. A non-list argument is returned in a one-element list (`flatten(5)` is `{5}`). Only lists are flattened, not other heads.

## Examples

### Basic examples

```ws
flatten({1, {2, {3, {4}}}})
flatten({1, {2, {3, {4}}}}, 1)
```
```text
{1, 2, 3, 4}
{1, 2, {3, {4}}}
```

### Scope

```ws
flatten({1, {2, {3, {4}}}}, 2)
flatten({})
flatten(5)
```
```text
{1, 2, 3, {4}}
{}
{5}
```

### Properties and relations

```ws
length(flatten({{1, 2}, {3, {4}}}))
flatten({{1, 2}, {3, 4}}) = join({1, 2}, {3, 4})
```
```text
4
[1, 2, 3, 4] = [1, 2, 3, 4]
```

## Related functions

[`join`](join.md) · [`partition`](partition.md) · [`dimensions`](dimensions.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

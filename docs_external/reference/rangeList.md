# rangeList

> `rangeList(n)`  
> the list {1, ..., n}; same as `range(n)`.
>
> `rangeList(a, b)`  
> the list of the values a, a + 1, ... not above b.
>
> `rangeList(a, b, step)`  
> the list of the values a, a + step, ... not above b.

*Module:* `wolfsymb.script`

## Details

- An alias of `range`, with the same behaviour (including the empty result for a negative step).

## Examples

### Basic examples

```ws
rangeList(4)
rangeList(3, 7)
```
```text
{1, 2, 3, 4}
{3, 4, 5, 6, 7}
```

### Properties and relations

```ws
rangeList(1, 3, 1/2)
rangeList(6) = range(6)
```
```text
{1, 3/2, 2, 5/2, 3}
[1, 2, 3, 4, 5, 6] = [1, 2, 3, 4, 5, 6]
```

## Related functions

[`range`](range.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

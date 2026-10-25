# intersection

> `intersection(l1, l2, ...)`  
> the sorted distinct elements common to all the lists.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Intersection[l1, l2, ...]`. The result is sorted and without repetitions.

## Examples

### Basic examples

```ws
intersection({1, 2, 3, 4}, {3, 4, 5}, {4, 3})
intersection({1, 2, 3}, {4})
```
```text
{3, 4}
{}
```

### Properties and relations

```ws
intersection({1, 2, 3}, {2, 3, 4}) = complement({1, 2, 3}, complement({1, 2, 3}, {2, 3, 4}))
```
```text
[2, 3] = [2, 3]
```

## Related functions

[`union`](union.md) · [`complement`](complement.md) · [`memberQ`](memberQ.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

# complement

> `complement(all, l1, l2, ...)`  
> the sorted distinct elements of `all` that occur in none of the other lists.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Complement[all, l1, l2, ...]`. The result is sorted and without repetitions.

## Examples

### Basic examples

```ws
complement({1, 2, 3, 4, 5}, {2, 4})
complement({1, 2, 3, 4, 5}, {2}, {5})
```
```text
{1, 3, 5}
{1, 3, 4}
```

### Scope

```ws
complement({3, 2, 1, 1}, {9})
complement({a, b}, {a, b})
```
```text
{1, 2, 3}
{}
```

### Properties and relations

```ws
union(complement({1, 2, 3}, {2}), {2}) = union({1, 2, 3})
```
```text
[1, 2, 3] = [1, 2, 3]
```

## Related functions

[`union`](union.md) · [`intersection`](intersection.md) · [`deleteCases`](deleteCases.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

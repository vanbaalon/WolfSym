# total

> `total(list)`  
> the sum of the elements of list (0 for the empty list).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Total[list]` (first level only). Elements may be symbols or equal-length lists, which are added elementwise (`total({{1, 2}, {3, 4}})` is `{4, 6}`).

## Examples

### Basic examples

```ws
total({1, 2, 3})
total({a, b})
```
```text
6
a + b
```

### Scope

```ws
total({{1, 2}, {3, 4}})
total({1/2, 1/3, 1/6})
total({})
```
```text
{4, 6}
1
0
```

### Properties and relations

```ws
total(range(100))
total(array(k |-> k^2, 4))
```
```text
5050
30
```

## Related functions

[`timesList`](timesList.md) · [`accumulate`](accumulate.md) · [`fold`](fold.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

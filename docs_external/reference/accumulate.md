# accumulate

> `accumulate(list)`  
> the running sums {e1, e1 + e2, e1 + e2 + e3, ...}.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Accumulate[list]`. Elements may be numbers, symbols or equal-length lists (summed elementwise); the empty list gives `{}`.

## Examples

### Basic examples

```ws
accumulate({1, 2, 3, 4})
accumulate({a, b, c})
```
```text
{1, 3, 6, 10}
{a, a + b, a + b + c}
```

### Scope

```ws
accumulate({{1, 2}, {3, 4}})
accumulate({1/2, 1/3, 1/6})
accumulate({})
```
```text
{{1, 2}, {4, 6}}
{1/2, 5/6, 1}
{}
```

### Properties and relations

```ws
differences(accumulate({2, 5, 7}))
last(accumulate(range(10))) = total(range(10))
```
```text
{5, 7}
55 = 55
```

## Related functions

[`differences`](differences.md) · [`total`](total.md) · [`fold`](fold.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

# differences

> `differences(list)`  
> the successive differences {e2 - e1, e3 - e2, ...}.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Differences[list]` (first order only; no order argument). Elements may be equal-length lists, differenced componentwise. A list of fewer than two elements gives `{}`.

## Examples

### Basic examples

```ws
differences({1, 4, 9, 16})
differences({1/2, 1/3, 1/6})
```
```text
{3, 5, 7}
{-1/6, -1/6}
```

### Scope

```ws
differences({{1, 1}, {2, 3}, {4, 8}})
differences({1})
```
```text
{{1, 2}, {2, 5}}
{}
```

### Properties and relations

```ws
differences(map(k |-> k^2, range(6)))
differences(accumulate({3, 1, 4, 1, 5})) = rest({3, 1, 4, 1, 5})
```
```text
{3, 5, 7, 9, 11}
[1, 4, 1, 5] = [1, 4, 1, 5]
```

## Related functions

[`accumulate`](accumulate.md) · [`total`](total.md) · [`partition`](partition.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

# range

> `range(n)`  
> the list {1, 2, ..., n}.
>
> `range(a, b)`  
> the list {a, a + 1, ..., } of the values a + k not above b.
>
> `range(a, b, step)`  
> the list {a, a + step, ...} of the values not above b.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Range[n]`, `Range[a, b]`, `Range[a, b, step]`. `rangeList` is the same function.
- The bounds and the step are exact numbers (integers or fractions, `range(0, 1, 1/4)`); the list is empty when the first element is already above the bound (`range(0)`, `range(5, 1)`).
- Difference from Mathematica: a negative step is not supported and gives the empty list (`range(10, 1, -3)` is `{}`, where Mathematica gives `{10, 7, 4, 1}`).

## Examples

### Basic examples

```ws
range(5)
range(2, 6)
```
```text
{1, 2, 3, 4, 5}
{2, 3, 4, 5, 6}
```

### Scope

```ws
range(0, 1, 1/4)
range(1/2, 3)
range(0)
range(10, 1, -3)
```
```text
{0, 1/4, 1/2, 3/4, 1}
{1/2, 3/2, 5/2}
{}
{}
```

### Properties and relations

```ws
total(range(100))
timesList(range(5))
map(k |-> k^2, range(5))
```
```text
5050
120
{1, 4, 9, 16, 25}
```

## Related functions

[`rangeList`](rangeList.md) · [`array`](array.md) · [`total`](total.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

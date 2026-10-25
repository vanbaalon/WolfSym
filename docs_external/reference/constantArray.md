# constantArray

> `constantArray(c, n)`  
> the list of n copies of c.
>
> `constantArray(c, {n1, n2, ...})`  
> the nested list of that shape, every entry c.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ConstantArray[c, n]`. The copies are the same expression (lists are not shared mutably), and a zero size gives `{}`.

## Examples

### Basic examples

```ws
constantArray(0, 3)
constantArray(a, {2, 3})
```
```text
{0, 0, 0}
{{a, a, a}, {a, a, a}}
```

### Properties and relations

```ws
dimensions(constantArray(x, {2, 5}))
constantArray(x, 0)
```
```text
{2, 5}
{}
```

## Related functions

[`array`](array.md) · [`dimensions`](dimensions.md) · [`padRight`](padRight.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

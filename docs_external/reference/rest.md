# rest

> `rest(list)`  
> list without its first element.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Rest[list]`. The rest of the empty list is `{}` (an error in Mathematica). A sum or product is read as a list of terms: `rest(a + b + c)` is the list `{b, c}`, not `b + c`.

## Examples

### Basic examples

```ws
rest({1, 2, 3})
rest({1})
```
```text
{2, 3}
{}
```

### Scope

```ws
rest({})
rest(a + b + c)
```
```text
{}
{b, c}
```

### Properties and relations

```ws
rest({1, 2, 3}) = drop({1, 2, 3}, 1)
prepend(rest({1, 2, 3}), 1)
```
```text
[2, 3] = [2, 3]
{1, 2, 3}
```

## Related functions

[`most`](most.md) · [`first`](first.md) · [`drop`](drop.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

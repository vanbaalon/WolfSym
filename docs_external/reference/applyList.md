# applyList

> `applyList(f, list)`  
> f called with the elements of list as its arguments: f(e1, e2, ...).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Apply[f, list]`, or `f @@ list`, at level 0. `f` is a name (the result stays symbolic) or a function taking one argument per element (`applyList((a, b) |-> a + b, {1, 2})` is 3).

## Examples

### Basic examples

```ws
applyList(f, {1, 2, 3})
applyList((a, b) |-> a + b, {1, 2})
```
```text
f(1, 2, 3)
3
```

### Properties and relations

```ws
applyList(f, {a, b}) = f(a, b)
timesList({2, 3, 4})
applyList((a, b, c) |-> a b c, {2, 3, 4})
```
```text
f(a, b) = f(a, b)
24
24
```

## Related functions

[`mapApply`](mapApply.md) · [`apply`](apply.md) · [`timesList`](timesList.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

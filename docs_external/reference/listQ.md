# listQ

> `listQ(e)`  
> true when e is a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ListQ[e]`. True for `{...}` and the empty list, false for a number, a symbol, a call of any other head, and a sum or product (which other list functions read as lists of terms but which are not lists).

## Examples

### Basic examples

```ws
listQ({1, 2})
listQ({})
listQ(5)
```
```text
true
true
false
```

### Scope

```ws
listQ(f(x))
listQ(a + b)
listQ({{1}, {2}})
```
```text
false
false
true
```

### Properties and relations

```ws
select({1, {2}, 3, {4, 5}}, listQ)
```
```text
{{2}, {4, 5}}
```

## Related functions

[`integerQ`](integerQ.md) · [`numberQ`](numberQ.md) · [`headQ`](headQ.md) · [`length`](length.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

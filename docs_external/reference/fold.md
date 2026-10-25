# fold

> `fold(f, x, list)`  
> f applied successively: f(f(f(x, e1), e2), e3), ...
>
> `fold(f, list)`  
> the same, starting from the first element of list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Fold[f, x, list]` and `Fold[f, list]`. `f` takes (accumulator, element). An empty list gives x in the 3-argument form; `fold(f, {})` is an error.

## Examples

### Basic examples

```ws
fold(f, x, {1, 2})
fold((a, b) |-> a + 2 b, 0, {1, 2, 3})
```
```text
f(f(x, 1), 2)
12
```

### Scope

```ws
fold((a, b) |-> f(a, b), {1, 2, 3})
fold(f, x, {})
```
```text
f(f(1, 2), 3)
x
```

### Properties and relations

```ws
fold((a, b) |-> 10 a + b, 0, {1, 2, 3})
fold((a, b) |-> a b, 1, range(5)) = timesList(range(5))
```
```text
123
120 = 120
```

## Related functions

[`nest`](nest.md) · [`nestList`](nestList.md) · [`accumulate`](accumulate.md) · [`total`](total.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

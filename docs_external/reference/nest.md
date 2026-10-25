# nest

> `nest(f, x, n)`  
> f applied n times to x.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Nest[f, x, n]`. `f` is a name or a pure function of one argument; n is a non-negative integer (`nest(f, x, 0)` is x).

## Examples

### Basic examples

```ws
nest(f, x, 3)
nest(x |-> 2 x, 1, 10)
```
```text
f(f(f(x)))
1024
```

### Properties and relations

```ws
nest(f, x, 0)
nest(f, x, 3) = last(nestList(f, x, 3))
```
```text
x
f(f(f(x))) = f(f(f(x)))
```

## Related functions

[`nestList`](nestList.md) · [`fold`](fold.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

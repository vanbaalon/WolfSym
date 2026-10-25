# lam

> `x |-> body`  
> an anonymous function of one variable.
>
> `(x, y) |-> body`  
> an anonymous function of several variables.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Function[x, body]`. The internal head `lam` is what `|->` produces; write the arrow.
- Free names in the body are read when the lambda is called (late binding, as for ordinary definitions): a global changed afterwards changes the result.
- `e @ subst(...)` inside a lambda body applies to the body: `s |-> e @ subst(u -> s)`.

## Examples

### Basic examples

```ws
f := t |-> t^2 + 1
f(3)
h := (x, y) |-> x - y
h(5, 2)
```
```text
10
3
```

### Late binding

```ws
k := 5
c := t |-> t + k
c(1)
k := 100
c(1)
```
```text
6
101
```

### As an argument

```ws
sq(x) := x^2
map(sq, {1, 2, 3})
map((t |-> t^3), {1, 2, 3})
```
```text
{1, 4, 9}
{1, 8, 27}
```

## Related functions

[`operators`](operators.md) · [`subst`](subst.md)

## Guides

[Scripts: the language](guide-script-language.md)

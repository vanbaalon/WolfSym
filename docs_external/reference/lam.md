# lam

> `x |-> body`  
> an anonymous function of one variable.
>
> `(x, y) |-> body`  
> an anonymous function of several variables.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Function[x, body]`. The internal head `lam` is what `|->` produces; write the arrow.
- The body extends over comparisons and logic: `x |-> x > 2` is a predicate (`select(l, x |-> x > 2)`) and `map(t |-> t^2, l)` works. Only `//`, `|>` and `@` end a lambda body.
- A pattern as the parameter makes a delayed pattern rule: `f(?x) |-> x^2` rewrites each `f(a)` to `a^2` (`cases({f(1), g(2), f(3)}, f(?x) |-> x^2)` is `{1, 9}`). Inside `/.` write the rule in parentheses, `e /. (f(?x) |-> x^2)`, because `/.` binds tighter than the left side of the arrow.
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

### Predicates

```ws
select({1, 2, 3, 4}, x |-> x > 2)
map(t |-> t^2, {1, 2, 3})
```
```text
{3, 4}
{1, 4, 9}
```

### Pattern rules

```ws
cases({p(1), g(2), p(3)}, p(?x) |-> x^2)
{p(1), g(2)} /. (p(?x) |-> x^2)
```
```text
{1, 9}
{1, g(2)}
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

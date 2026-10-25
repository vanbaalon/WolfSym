# headQ

> `headQ(expr, head)`  
> true when the head of expr is the named head (a string).

*Module:* `wolfsymb.script`

## Details

- Mathematica: the test behind patterns `x_Integer`, `x_Symbol`, `x_List`, ... (`Head[expr] === h`). The head is a string: "Integer", "Rational" (any rational number, integers included), "Complex", "Symbol", "List", "Plus", "Times", "Power", or the name of a function `"f"` for `f(...)`. Use it inside `cond(?n, headQ(n, "Integer"))` patterns or in a predicate.

## Examples

### Basic examples

```ws
headQ(5, "Integer")
headQ(1/2, "Integer")
headQ(1/2, "Rational")
```
```text
true
false
true
```

### Scope

```ws
headQ(x, "Symbol")
headQ(x + y, "Plus")
headQ(x y, "Times")
headQ(x^2, "Power")
headQ(f(x), "f")
headQ({1}, "List")
headQ(2 I, "Complex")
```
```text
true
true
true
true
true
true
true
```

### Properties and relations

```ws
select({1, x, 2, f(x), y}, e |-> headQ(e, "Symbol"))
```
```text
{x, y}
```

## Related functions

[`matchQ`](matchQ.md) · [`cases`](cases.md) · [`select`](select.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

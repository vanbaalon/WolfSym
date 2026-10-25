# matchQ

> `matchQ(expr, pattern)`  
> true when expr matches pattern.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `MatchQ[expr, pattern]`. FacetIR patterns: `?x` (named blank), `?_`, `?_...` (any sequence), `cond(?n, test)` (a blank with a condition). A pattern without blanks is a literal compared by equality. The whole expression must match: `f(1, 2)` does not match `f(?a)`.

## Examples

### Basic examples

```ws
matchQ(f(1, 2), f(?a, ?b))
matchQ(f(1, 2), f(?a))
```
```text
true
false
```

### Scope

```ws
matchQ(5, cond(?n, headQ(n, "Integer")))
matchQ(f(1, 2, 3), f(?_...))
matchQ({1, 2}, {1, 2})
matchQ(x, y)
```
```text
true
true
true
false
```

### Properties and relations

```ws
select({f(1), g(2), f(3)}, e |-> matchQ(e, f(?_))) = cases({f(1), g(2), f(3)}, f(?_))
```
```text
[f(1), f(3)] = [f(1), f(3)]
```

## Related functions

[`cases`](cases.md) · [`deleteCases`](deleteCases.md) · [`headQ`](headQ.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

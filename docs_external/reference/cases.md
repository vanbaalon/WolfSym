# cases

> `cases(list, pattern)`  
> the elements of list that match pattern.
>
> `cases(list, pattern -> rhs)`  
> rhs evaluated with the pattern variables bound, for each matching element.
>
> `cases(expr, pattern, levels)`  
> the matching parts of expr at the levels (an integer n for levels 1..n, or {lo, hi}, hi may be inf), depth first.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Cases[list, pattern]`, `Cases[list, pattern -> rhs]` and `Cases[expr, pattern, levels]`.
- Patterns are FacetIR patterns: a named blank `?x`, an anonymous `?_`, a sequence `?a...`, and a conditional `cond(?n, test)` such as `cond(?n, headQ(n, "Integer"))`. A literal matches by equality (`cases({1, a, 2}, 2)` is `{2}`).
- The rule form is written with `->` or `|->`: `f(?x) |-> x^2` is a delayed rule whose right side is evaluated for each match.

## Examples

### Basic examples

```ws
cases({1, a, 2, f(x), 3}, cond(?n, headQ(n, "Integer")))
```
```text
{1, 2, 3}
```

```ws
cases({f(1), g(2), f(3)}, f(?x))
```
```text
{f(1), f(3)}
```

### Scope

```ws
cases({f(1), g(2), f(3)}, f(?x) -> x^2)
cases({f(1), g(2), f(3)}, f(?x) |-> x^2)
```
```text
{1, 9}
{1, 9}
```

```ws
cases({G(1, 2), H(3), {G(4)}}, G(?a...))
cases({G(1, 2), H(3), {G(4)}}, G(?a...), {1, inf})
```
```text
{G(1, 2)}
{G(1, 2), G(4)}
```

### Properties and relations

```ws
cases({1, a, 2}, 2)
length(cases({f(1), g(2), f(3)}, f(?_)))
```
```text
{2}
2
```

## Related functions

[`deleteCases`](deleteCases.md) · [`matchQ`](matchQ.md) · [`select`](select.md) · [`headQ`](headQ.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

# position

> `position(expr, p)`  
> the list of the positions {k1, k2, ...} of the parts of expr that match p (a value or a pattern), at every level.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Position[expr, pattern]`. Every level is searched, children before their parents (Mathematica's order), and p may be a pattern as for `cases`; a value is compared by equality. Each position is a list of indices, 1-based: `position({{1, 2}, {3, 1}}, 1)` is `{{1, 1}, {2, 2}}`. A missing p gives `{}`.

## Examples

### Basic examples

```ws
position({a, b, a, c, a}, a)
```
```text
{{1}, {3}, {5}}
```

### Scope

```ws
position({f(a), g(b)}, f(a))
position({1, 2}, 9)
position({{1, 2}, {3, 1}}, 1)
position({f(1), g(2), {f(3)}}, f(?x))
```
```text
{{1}}
{}
{{1, 1}, {2, 2}}
{{1}, {3, 1}}
```

### Properties and relations

```ws
L := {a, b, a, c}
map(p |-> part(L, first(p)), position(L, a))
```
```text
{a, a}
```

## Related functions

[`count`](count.md) · [`memberQ`](memberQ.md) · [`part`](part.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

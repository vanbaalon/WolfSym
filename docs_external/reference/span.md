# span

> `span(i, j)`  
> the parts i through j, for use as an index in `part`.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `i ;; j` (`Span`). Negative ends count from the end: `span(2, -1)` is from the second part to the last. `;;` itself cannot be written in a script, because `;` separates statements; use `span`, or `i .. j` when both ends are positive. `span` is only meaningful as an argument of `part`; alone it stays an unevaluated `Span(i, j)`.

## Examples

### Basic examples

```ws
part({a, b, c, d, e}, span(2, 4))
part({a, b, c, d, e}, span(2, -1))
```
```text
{b, c, d}
{b, c, d, e}
```

### Scope

```ws
part({{1, 2, 3}, {4, 5, 6}}, All, span(2, 3))
span(2, 3)
```
```text
{{2, 3}, {5, 6}}
Span(2, 3)
```

### Properties and relations

```ws
part({a, b, c, d, e}, 2 .. 4) = part({a, b, c, d, e}, span(2, 4))
part({a, b, c}, span(1, -1)) = {a, b, c}
```
```text
[b, c, d] = [b, c, d]
[a, b, c] = [a, b, c]
```

## Related functions

[`part`](part.md) · [`take`](take.md) · [`drop`](drop.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

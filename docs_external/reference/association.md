# association

> `association(k1 -> v1, k2 -> v2, ...)`  
> the association <|k1 -> v1, ...|>.
>
> `association({rules})`  
> the association of a list of rules.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Association[...]` and the literal `<|...|>`. Later values of a repeated key replace earlier ones; the key keeps its first position.
- Keys may be numbers, symbols, expressions, strings or lists; they compare structurally.
- `a(k)` (Mathematica `a[k]`) looks a key up; `map(f, a)` maps the values; `normal(a)` is the list of rules; `length(a)` counts the keys; a number times an association scales the values.

## Examples

### Basic examples

```ws
a := association(x -> 1, y -> 2)
a
a(y)
association({p -> 1, p -> 2})
```
```text
<|x -> 1, y -> 2|>
2
<|p -> 2|>
```

### Scope

```ws
a := association(x -> 1, y -> 2)
map(v |-> v^2, a)
normal(3 a)
length(a)
```
```text
<|x -> 1, y -> 4|>
{x -> 3, y -> 6}
2
```

## Related functions

[`lookup`](lookup.md) · [`associationThread`](associationThread.md) · [`keys`](keys.md) · [`values`](values.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

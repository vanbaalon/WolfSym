# replacePart

> `replacePart(l, i -> new)`  
> l with its part i replaced (i an index, {i, j} or {{i, j}, ...}).
>
> `replacePart(l, {rules})`  
> several replacements.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `ReplacePart[list, pos -> new]` on nested lists; negative indices count from the end.

## Examples

### Basic examples

```ws
replacePart({0, 0, 0}, 2 -> 1)
replacePart({{0, 0}, {0, 0}}, {1, 2} -> 1)
replacePart({{0, 0}, {0, 0}}, {{1, 1}, {2, 2}} -> 1)
```
```text
{0, 1, 0}
{{0, 1}, {0, 0}}
{{1, 0}, {0, 1}}
```

## Related functions

[`part`](part.md) · [`mapAt`](mapAt.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)

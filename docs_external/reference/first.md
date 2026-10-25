# first

> `first(list)`  
> the first element of list (or the first term or factor of a sum or product).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `First[list]`. An empty list raises an internal index error rather than a clean message. A sum or product gives its first term or factor in canonical order (`first(a + b)` is `a`); an atom is an error.

## Examples

### Basic examples

```ws
first({7, 8, 9})
first({{1, 2}, {3}})
```
```text
7
{1, 2}
```

### Scope

```ws
first(a + b)
first(f(x, y))
```
```text
a
x
```

### Properties and relations

```ws
first({7, 8, 9}) = part({7, 8, 9}, 1)
first(rest({7, 8, 9}))
```
```text
7 = 7
8
```

## Related functions

[`last`](last.md) · [`rest`](rest.md) · [`part`](part.md)

## Guides

[Scripts: lists and structure](guide-script-lists.md)

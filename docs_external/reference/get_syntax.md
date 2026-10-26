# get_syntax

> `get_syntax()`  
> the current display syntax, "facet" or "mathematica".

*Module:* `wolfsymb`

## Details

- The value set by `set_syntax`, or inside a `with syntax(...)` block the block's syntax. The default is "facet" (FacetIR Surface).
- It decides how `str`/`repr` print expressions and which dialect `parse` and `run` read when no dialect is given; `to_text(e)` and `to_mathematica(e)` are independent of it.

## Examples

### Basic examples

```python
get_syntax()
```
```text
= facet
```

```python
with syntax('mathematica'):
    inner = get_syntax()
inner, get_syntax()
```
```text
= ('mathematica', 'facet')
```

## Related functions

[`set_syntax`](set_syntax.md) · [`syntax`](syntax.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

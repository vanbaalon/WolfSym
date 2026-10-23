# set_syntax

> `set_syntax("facet")`  
> print expressions in FacetIR Surface (the default) and parse Surface by default.
>
> `set_syntax("mathematica")`  
> print in Mathematica InputForm and parse Mathematica by default.

*Module:* `wolfsymb`

## Details

- Affects `repr`/`str` of expressions, series and limit values, and the default dialect of `parse` and `run`. It is presentation only and never changes what an expression is.
- The setting is global to the process; use the context manager `syntax(...)` for a temporary switch.
- Other names raise `ValueError`.

## Examples

### Basic examples

```python
set_syntax('mathematica')
s = repr(sin(x)**2 + pi)
set_syntax('facet')
s
```
```text
= Sin[x]^2 + Pi
```

```python
get_syntax()
```
```text
= facet
```

### Possible issues

```python
# raises
set_syntax('latex')
```
```text
! ValueError: syntax must be one of ('facet', 'mathematica')
```

## Related functions

[`get_syntax`](get_syntax.md) · [`syntax`](syntax.md) · [`to_text`](to_text.md) · [`parse`](parse.md) · [`to_mathematica`](to_mathematica.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

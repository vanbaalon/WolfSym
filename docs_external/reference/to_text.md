# to_text

> `to_text(e)`  
> `e` in the FacetIR Surface projection.
>
> `to_text(e, projection)`  
> `e` in "surface", "strict", "core", "object", "latex", "mathematica" or "fullform".

*Module:* `wolfsymb`

## Details

- Surface is the readable infix form (with `-`, `/` and `sqrt`); Strict writes every operator as a call; Core is an S-expression; Object is JSON with `head`/`args` and typed atoms (`int`, `rat`, `sym`).
- `"latex"` is the same as `latex(e)`; `"mathematica"` and `"fullform"` as `to_mathematica(e)` and `to_mathematica(e, full_form=True)`.
- The four FacetIR projections are read back exactly by `parse(text, projection)`.
- `to_text` does not depend on `set_syntax`; `str(e)` and `repr(e)` do.
- An unknown projection raises `UnsupportedInterchangeError`.

## Examples

### Basic examples

```python
e = (x + 1)**2/(y - 2) - I*x/3
to_text(e)
```
```text
= (x + 1)^2 / (y - 2) - 1/3 * I * x
```

```python
to_text(e, 'core')
```
```text
= (+ (* (* -1/3 I) x) (* (^ (+ x 1) 2) (^ (+ y -2) -1)))
```

### Scope

```python
to_text(e, 'strict')
```
```text
= +(*(*(rat(-1, 3), I), x), *(^(+(x, 1), 2), ^(+(y, -2), -1)))
```

```python
to_text(x/3 + 1, 'object')
```
```text
= {"head":"+","args":[{"head":"*","args":[{"atom":"rat","value":"1/3"},{"atom":"sym","value":"x"}]},{"atom":"int","value":"1"}]}
```

```python
to_text(e, 'mathematica')
```
```text
= (x + 1)^2/(y + -2) + -(1/3*I*x)
```

```python
to_text(e, 'fullform')
```
```text
= Plus[Times[Complex[0, Rational[-1, 3]], x], Times[Power[Plus[1, x], 2], Power[Plus[-2, y], -1]]]
```

```python
to_text(diff(f(x), x)), to_text(diff(f(x**2), x))
```
```text
= ('diff[x](f(x))', '2 * x * fderiv(f, seq{1}, x^2)')
```

### Possible issues

```python
# raises
to_text(e, 'json')
```
```text
! UnsupportedInterchangeError: unknown projection 'json'
```

## Algorithms and credits

- Syntax: FacetIR, [github.com/vanbaalon/facet-ir](https://github.com/vanbaalon/facet-ir), with its
  Surface, Strict, Core (S-expression) and Object (JSON) projections. WolfSymb has no syntax of its own.

## Related functions

[`parse`](parse.md) · [`latex`](latex.md) · [`to_mathematica`](to_mathematica.md) · [`set_syntax`](set_syntax.md) · [`serialize`](serialize.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

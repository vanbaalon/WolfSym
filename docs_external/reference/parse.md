# parse

> `parse(text)`  
> the expression written in `text` (FacetIR Surface by default).
>
> `parse(text, dialect)`  
> reads the dialect "surface", "strict", "core", "object" or "mathematica".
>
> `parse(text, symbols={name: expr})`  
> resolves the names in `symbols` first.

*Module:* `wolfsymb`

## Details

- Dialects: the FacetIR projections Surface (`x^2 + sin(x)`), Strict (`+(x, 1)`, `rat(1, 3)`), Core (S-expressions `(+ x 1)`) and Object (JSON), and `"mathematica"` (InputForm or FullForm, see `from_mathematica`). Without a dialect the current syntax decides (`set_syntax`).
- Reading applies L0 only and never evaluates code. The one exception is `diff[x](...)` (Mathematica `D[...]`), which is evaluated.
- Unknown function names are declared in the target context with the arity used; `strict=True` makes them errors instead. `context=` chooses the context of the result.
- Operation heads (`expand(...)`, `simplify(...)`), binders, sets, rules and `@`-attributes raise `UnsupportedInterchangeError`; use `run` for operations.
- Real literals (`1.5`) raise `ExactnessError`; malformed text raises `ParseError` with the offset.
- Prefix minus binds below `^` (`-x^2` is `-(x^2)`); juxtaposition multiplies (`2 x`, `a b`, `(a + b)(c - d)`; `f (x)` with a space is a product); `e /. x -> v` substitutes, `e // f` applies f; `u'(x)` and `diff[x : 2](f)` differentiate (FacetIR amendment of 24 October 2026).
- Mathematica: `ToExpression[text, InputForm]` without evaluation.

## Examples

### Basic examples

```python
parse('x^2 + sin(x)/3')
```
```text
= x^2 + sin(x) / 3
```

```python
parse('x^2 + sin(x)') == x**2 + sin(x)
```
```text
= True
```

```python
parse('2 x^2 - 3x + 1 /. x -> 2')
```
```text
= 3
```

```python
parse("u''(x) + u(x)")
```
```text
= u(x) + diff[x, x](u(x))
```

### Scope

```python
parse('+(*(2, x), rat(1, 3))', 'strict')
```
```text
= 2 * x + 1/3
```

```python
parse('(+ (^ x 2) (* -1/3 y))', 'core')
```
```text
= x^2 - y / 3
```

```python
parse('{"head":"sin","args":[{"atom":"sym","value":"x"}]}', 'object')
```
```text
= sin(x)
```

```python
parse('x^2 + Sin[x]', 'mathematica')
```
```text
= x^2 + sin(x)
```

```python
parse('diff[x](x^3 + f(x))')
```
```text
= 3 * x^2 + diff[x](f(x))
```

### Options

```python
parse('a*b', symbols={'a': x + 1})
```
```text
= b * (x + 1)
```

```python
p = parse('psi(x, y)')
p.head
```
```text
= <wolfsymb.FunctionHead psi/2>
```

```python
# raises
parse('undeclared(x)', strict=True)
```
```text
! ParseError: unknown function 'undeclared'
```

```python
parse('u + 1', context=context(metric='mostly-minus')).context.conventions
```
```text
= {'metric': 'mostly-minus'}
```

### Properties and relations

Every projection round-trips:


```python
e = (x + 1)**2/(y - 2) - I*x/3
all(parse(to_text(e, p), p) == e for p in ('surface', 'strict', 'core', 'object'))
```
```text
= True
```

### Possible issues

Unary minus binds tighter than ^ in FacetIR:


```python
parse('-x^2')
```
```text
= -x^2
```

```python
# raises
parse('2 x')
```
```text
= 2 * x
```

```python
# raises
parse('1.5*x')
```
```text
! ExactnessError: real literal '1.5': WolfSymb works with exact numbers; write it as a rational
```

```python
# raises
parse('expand((x + 1)^2)')
```
```text
! UnsupportedInterchangeError: FacetIR head 'expand' is not supported by this WolfSymb version
```

```python
# raises
parse('a_k')
```
```text
! UnsupportedInterchangeError: FacetIR head 'idx' is not supported by this WolfSymb version
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `symbols` | Mapping[str, Expr] \| None | `None` | Names in ``symbols`` are resolved first; with ``strict=True`` unknown names are errors instead of new declarations. |
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |
| `strict` | bool | `False` | Names in ``symbols`` are resolved first; with ``strict=True`` unknown names are errors instead of new declarations. |

## Algorithms and credits

- Syntax: FacetIR, [github.com/vanbaalon/facet-ir](https://github.com/vanbaalon/facet-ir), with its
  Surface, Strict, Core (S-expression) and Object (JSON) projections. WolfSymb has no syntax of its own.

- Mathematica syntax: the Wolfram Language
  [InputForm](https://reference.wolfram.com/language/ref/InputForm.html) and
  [FullForm](https://reference.wolfram.com/language/ref/FullForm.html) (Wolfram Research).

## Related functions

[`to_text`](to_text.md) · [`from_mathematica`](from_mathematica.md) · [`set_syntax`](set_syntax.md) · [`run`](run.md) · [`deserialize`](deserialize.md) · [`function`](function.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

# latex

> `latex(e)`  
> LaTeX source for `e` (output only).

*Module:* `wolfsymb`

## Details

- The same as `to_text(e, "latex")`. Built-ins use `\sin`, `\Gamma`, `\zeta`, …; i prints as `\mathrm{i}`, γ_E as `\gamma_{E}`, Greek symbol names as Greek letters, other multi-letter names in `\mathrm`.
- Derivatives of user functions print with `\partial`.
- In Jupyter, expressions render through `_repr_latex_`, which wraps this in `$...$`.
- There is no LaTeX reader. Mathematica: `TeXForm[e]`.

## Examples

### Basic examples

```python
latex((x + 1)**2/(y - 2) - I*x/3)
```
```text
= \frac{\left(x + 1\right)^{2}}{y - 2} - \frac{1}{3} \mathrm{i} x
```

```python
latex(sqrt(x)/2 + x**Fraction(1, 3))
```
```text
= \frac{\sqrt{x}}{2} + x^{\frac{1}{3}}
```

### Scope

```python
latex(symbol('alpha')*symbol('beta2') + gamma(x) + EulerGamma)
```
```text
= \alpha \mathrm{beta2} + \gamma_{E} + \Gamma\left(x\right)
```

```python
latex(diff(f(x), x))
```
```text
= \frac{\partial}{\partial x} f\left(x\right)
```

### Options

```python
latex(x**2/y, page_width=None)
```
```text
= \frac{x^{2}}{y}
```

### Possible issues

E is exp(1) and prints with an explicit exponent:


```python
latex(E)
```
```text
= e^{1}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `page_width` | float \| None | `None` | Omit ``page_width`` for the original canonical single-line projection. For pagination use ``wolfsymb.math_layout.layout_latex`` on that projection. |

## Related functions

[`to_text`](to_text.md) · [`to_mathematica`](to_mathematica.md) · [`Expr`](Expr.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

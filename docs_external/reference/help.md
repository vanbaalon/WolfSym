# help

> `help(name)`  
> prints the usage card: the call forms, the main options, one example.
>
> `help(name, full=True)`  
> prints everything: details, options, conventions, errors, all examples.
>
> `help("*pattern*")`  
> lists the functions whose names (or aliases) match, with their summaries.

*Module:* `wolfsymb`

## Details

- Names are matched case-insensitively and through aliases: Mathematica names (`Integrate`), script names (`trigExpand`) and siblings documented on one page (`besselY` → `besselJ`).
- An unknown name prints the nearest names ("did you mean").
- The same views: `?name`, `??name`, `?*pat*` and `?? words` in the REPL, `help(f)` in scripts, `wolfsymb help NAME [--full] [--json]` on the command line. IPython's `?` shows the docstrings, which every export has.
- The content is the reference index `_help.json` shipped in the package (schema wolfsymb-help/1).

## Examples

### Basic examples

```python
help('ellipticK')
```
```text
ellipticK(m)
    the complete elliptic integral of the first kind, parameter m.

ellipticE(m)
    the complete elliptic integral of the second kind.

More: help('ellipticK', full=True)
```

```python
help('*elliptic*')
```
```text
elliptic.definite            Definite elliptic integrals by Carlson's reduction (the engine behind integrate's elliptic route).
elliptic.GR                  Gradshteyn-Ryzhik's modulus conventions: F(φ, k) = ellipticF(φ, k²), Π(φ, n, k) = ellipticPi(n, φ, k²).
elliptic.to_carlson          Legendre's elliptic integrals rewritten in Carlson's symmetric forms.
ellipticE                    the complete elliptic integral of the first kind, parameter m.
ellipticF                    The incomplete elliptic integrals F(φ|m) and E(φ|m), parameter m = k².
ellipticK                    the complete elliptic integral of the first kind, parameter m.
ellipticPi                   The elliptic integral of the third kind Π(n; φ|m).
```

### Scope

```python
help('Integrate')  # the Mathematica name
```
```text
integrate(f, x)
    an antiderivative of f in x (no constant).

integrate(f, x, a, b)
    the definite integral from a to b (a, b may be -oo, oo).

integrate(f, x, a, b, assume="a > b > u > c")
    a definite integral with parameters, valid in the stated region.

integrate(f, x, a, b, backend="arb", digits=30)
    the numerical value as a certified `Ball`.

Options: assume=None, backend='exact', digits=30

More: help('integrate', full=True)
```

```python
help('integrat')
```
```text
no help for 'integrat'; did you mean integrate, expIntegralEi, Indeterminate, integerPartitions?
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `obj` |  | `None` |  |
| `full` | bool | `False` | Prints help: the usage card, the full page (full=True), or for a pattern with * or ? the matching names with their summaries; any other object falls back to Python's help. |

## Related functions

[`info`](info.md) · [`names`](names.md) · [`search`](search.md) · [`options`](options.md) · [`guide`](guide.md) · [`explain`](explain.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

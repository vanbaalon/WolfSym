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
algint.pseudoelliptic        Decides whether an integral of R(x, √P) (deg P = 3, 4, rational coefficients) is elementary.
elliptic.definite            Definite elliptic integrals by Carlson's reduction (the engine behind integrate's elliptic route).
elliptic.GR                  Gradshteyn-Ryzhik's modulus conventions: F(φ, k) = ellipticF(φ, k²), Π(φ, n, k) = ellipticPi(n, φ, k²).
elliptic.to_carlson          Legendre's elliptic integrals rewritten in Carlson's symmetric forms.
elliptic_theta               Jacobi theta_j(z,q); the two-argument form sets z=0.
ellipticE                    the complete elliptic integral of the first kind, parameter m.
ellipticF                    The incomplete elliptic integrals F(φ|m) and E(φ|m), parameter m = k².
ellipticK                    the complete elliptic integral of the first kind, parameter m.
ellipticPi                   The elliptic integral of the third kind Π(n; φ|m).
ellipticTheta                Jacobi theta_j(z,q); the two-argument form sets z=0.
hyperelliptic.numeric_value  The value of an antiderivative with unevaluated `integral` nodes, by certified quadrature.
hyperelliptic.reduce         Hermite reduction in the hyperelliptic function field y² = s(x) (genus ≥ 2) over Q(parameters).
telescoping.ellipticMoment   Moments of the complete elliptic integrals over the modulus (G&R 6.14x), exactly.
```

### Scope

```python
help('Integrate')  # the Mathematica name
```
```text
integrate(f, x)
    an antiderivative of f in x (no constant).

integrate(f, x, assumptions=conditions, report=True)
    scoped refinement plus retained input-domain and residual-assumption metadata.

integrate(f, x, a, b)
    the definite integral from a to b (a, b may be -oo, oo).

integrate(f, x, a, b, assume="a > b > u > c")
    a definite integral with parameters, valid in the stated region.

integrate(f, x, a, b, backend="arb", digits=30)
    the numerical value as a certified `Ball`.

integrate(f, x, special=False)
    an elementary antiderivative only; NonElementaryError with a proof when none exists.

integrate(f, x, rational_forms="radicals")
    logarithmic parts of rational integrals as explicit real forms whatever their size.

integrate(f, x, real=True)
    logarithms of real functions that change sign written as log(u²)/2 (= log|u|): integrate(1/x, x, real=True) = log(x²)/2.

Options: assume=None, assumptions=None, backend='exact', digits=30, rational_forms='auto', real=False, report=False, special=True

More: help('integrate', full=True)
```

```python
help('integrat')
```
```text
no help for 'integrat'; did you mean integrate, floor, integerQ, sinIntegral, logIntegral?
```

### Options

```python
help('diff', full=False)
```
```text
diff(f, x)
    the exact derivative ∂f/∂x.

diff(f, x, n)
    the n-th derivative ∂ⁿf/∂xⁿ (all orders computed at once).

More: help('diff', full=True)
```

```python
help(obj=None)
```
```text
help(name) · help(name, full=True) · help('*pattern*') · search('words') · info(name) · options(name) · guide() · explain('E_CODE')
```

### Scripts

```ws
help("diff")
```
```text
diff(f, x)
    the exact derivative ∂f/∂x.

diff(f, x, n)
    the n-th derivative ∂ⁿf/∂xⁿ (all orders computed at once).

More: help('diff', full=True)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `obj` |  | `None` | What to show: a function name, alias or Mathematica name ('ellipticK', 'Integrate'), a glob pattern with * or ? ('*elliptic*', listing the matching names), or a function object; any other object falls back to Python's help(), and None (default) prints the overview of the help commands. |
| `full` | bool | `False` | False (default) prints the usage card (forms, options, one example); True prints the whole page: details, options table, conventions, errors, numerics, all examples and related functions. |

## Related functions

[`info`](info.md) · [`names`](names.md) · [`search`](search.md) · [`options`](options.md) · [`guide`](guide.md) · [`explain`](explain.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

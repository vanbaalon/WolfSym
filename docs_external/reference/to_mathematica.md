# to_mathematica

> `to_mathematica(e)`  
> `e` in Mathematica InputForm.
>
> `to_mathematica(e, full_form=True)`  
> `e` in Mathematica FullForm.

*Module:* `wolfsymb`

## Details

- Built-in heads map to their Mathematica names (`Sin`, `Gamma`, `PolyGamma`, `Zeta`, …); multiple zeta values print as `MZV[s1, ..., sk]`, harmonic polylogarithms as `HPL[{m...}, x]`, Goncharov polylogarithms as `G[{a...}, y]`, the noncommutative product as `a**b`.
- Derivatives print as `Derivative[n...][f][args]`; `E` prints as `Exp[1]`; Greek names print as named characters (`alpha` → `\[Alpha]`).
- FullForm writes `Rational[p, q]` and `Complex[a, b]` explicitly; the order of arguments follows Mathematica's (constants first).
- The output reads back with `from_mathematica` (and in Mathematica with `ToExpression`).

## Examples

### Basic examples

```python
e = (x + 1)**2/(y - 2) + pi*sin(x) - I*x/3
to_mathematica(e)
```
```text
= Pi*Sin[x] - 1/3*I*x + (x + 1)^2/(y - 2)
```

```python
to_mathematica(e, full_form=True)
```
```text
= Plus[Times[Pi, Sin[x]], Times[Complex[0, Rational[-1, 3]], x], Times[Power[Plus[1, x], 2], Power[Plus[-2, y], -1]]]
```

### Scope

```python
to_mathematica(diff(f(x), x)), to_mathematica(zeta(3, 5)), to_mathematica(gamma(x))
```
```text
= ('Derivative[1][f][x]', 'MZV[3, 5]', 'Gamma[x]')
```

```python
to_mathematica(symbol('alpha')**2 + E)
```
```text
= \[Alpha]^2 + Exp[1]
```

### Properties and relations

```python
from_mathematica(to_mathematica(e)) == e
```
```text
= True
```

### Possible issues

Symbol names are not escaped: a symbol E (or N, Pi, ...) means the built-in in Mathematica:


```python
to_mathematica(symbol('E')), from_mathematica(to_mathematica(symbol('E')))
```
```text
= ('E', exp(1))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `full_form` | bool | `False` | to_mathematica(e, full_form=True) `e` in Mathematica FullForm. Options: full_form=False Example: e = (x + 1)**2/(y - 2) + pi*sin(x) - I*x/3 to_mathematica(e) = Pi*Sin[x] - 1/3*I*x + (x + 1)^2/(y - 2) More: help('to_mathematica', full=True) |

## Algorithms and credits

- Mathematica syntax: the Wolfram Language
  [InputForm](https://reference.wolfram.com/language/ref/InputForm.html) and
  [FullForm](https://reference.wolfram.com/language/ref/FullForm.html) (Wolfram Research).

## Related functions

[`from_mathematica`](from_mathematica.md) · [`to_text`](to_text.md) · [`set_syntax`](set_syntax.md) · [`syntax`](syntax.md) · [`latex`](latex.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

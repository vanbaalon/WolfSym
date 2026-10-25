# run

> `run(text)`  
> evaluates text containing operations (series, limits, expand, factor, N, ...) in FacetIR surface syntax.
>
> `run(text, dialect="mathematica")`  
> the same in Mathematica syntax: `Series[f, {x, 0, 4}]`, `Limit[...]`, `Factor[...]`, `N[e, d]`, `D[f, x]`.

*Module:* `wolfsymb`

## Details

- Returns an expression, a `Series`, a limit value or a `Ball` (numerical value), according to the outermost operation.
- FacetIR ↔ Mathematica: `series[x -> a](f) @ need(order(n))` ↔ `Series[f, {x, a, n}]`; `lim[x -> a](f) @ from(above)` ↔ `Limit[f, x -> a, Direction -> "FromAbove"]`; `normal(S)` ↔ `Normal[S]`; `seriesCoefficient(f, x, a, n)` ↔ `SeriesCoefficient[f, {x, a, n}]`; `expand`, `together`, `cancel`, `factor` ↔ `Expand`, `Together`, `Cancel`, `Factor`; `N(e) @ need(digits(d))` ↔ `N[e, d]`. The point `inf` (Mathematica `Infinity`) is +∞.
- The default dialect follows `set_syntax`. `symbols={name: expr}` binds identifiers; `strict=True` makes unknown identifiers an error instead of new symbols; `context` selects the context.
- Options of the polynomial operations: `expand(e) @ need(modulus(p))` ↔ `Expand[e, Modulus -> p]` (also `together`, `cancel`, `factor`; p a word-size prime, `Modulus -> 0` is the default) and `factor(e) @ need(gaussian)` ↔ `Factor[e, GaussianIntegers -> True]` or `Extension -> I`. Other options are rejected, not ignored. Other heads are kept as unevaluated calls.
- Mathematica's LibraryLink bridge (`mathematica/WolfSymb.wl`, `WolfSymbRun[expr]`) calls this function.

## Examples

### Basic examples

```python
run('series[x -> 0](sin(x)/x) @ need(order(4))')
```
```text
= 1 - x^2 / 6 + x^4 / 120 + O(x^5)
```

```python
run('Series[Sin[x]/x, {x, 0, 4}]', dialect='mathematica')
```
```text
= 1 - x^2 / 6 + x^4 / 120 + O(x^5)
```

### Scope

```python
run('lim[x -> 0](sin(x)/x)')
```
```text
= 1
```

```python
run('Limit[(1 + 1/n)^n, n -> Infinity]', dialect='mathematica')
```
```text
= exp(1)
```

```python
run('N(pi) @ need(digits(30))')
```
```text
= 3.14159265358979323846264338328
```

```python
run('Factor[x^4 - 1]', dialect='mathematica')
```
```text
= (x^2 + 1) * (x - 1) * (x + 1)
```

```python
run('D[x^3 Sin[x], x]', dialect='mathematica')
```
```text
= x^3 * cos(x) + 3 * x^2 * sin(x)
```

```python
run('SeriesCoefficient[Exp[x], {x, 0, 5}]', dialect='mathematica')
```
```text
= 1/120
```

### Options

```python
run('expand(c*(x + 1))', symbols={'c': a})
```
```text
= a * x + a
```

```python
run('Factor[x^4 + 1, Modulus -> 2]', dialect='mathematica')
```
```text
= (x + 1)^4
```

```python
run('factor(x^4 + 1) @ need(gaussian)')
```
```text
= (x^2 - I) * (x^2 + I)
```

```python
# raises: strict mode rejects undeclared identifiers
run('Together[1/x + 1/y]', dialect='mathematica', strict=True)
```
```text
! ParseError: unknown symbol 'x'
```

### Possible issues

```python
# raises: unsupported options are errors, not ignored
run('Expand[(x + 1)^2, Trig -> True]', dialect='mathematica')
```
```text
! ParseError: Mathematica input: Expand: option Trig is not supported at offset 31
  hint: 
    Expand[(x + 1)^2, Trig -> True]
                                   ^
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `dialect` | str \| None | `None` | the input syntax: "native" (FacetIR) or "mathematica" |
| `symbols` | Mapping[str, Expr] \| None | `None` | a mapping name -> Expr for identifiers in the text |
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |
| `strict` | bool | `False` | refuse ambiguous syntax instead of choosing a reading |

## Related functions

[`parse`](parse.md) · [`series`](series.md) · [`limit`](limit.md) · [`evaluate`](evaluate.md) · [`expand`](expand.md) · [`factor`](factor.md) · [`set_syntax`](set_syntax.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)

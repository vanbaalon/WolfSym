# ncmul

> `ncmul(a, b, ...)`  
> the noncommutative product a·b·… (FacetIR head; Mathematica `a ** b`).

*Module:* `wolfsymb`

## Details

- A built-in variadic head of the kernel: build it with `parse("ncmul(a, b)")` or `from_mathematica("a ** b")`; Mathematica's `NonCommutativeMultiply`. It is not a script builtin (scripts declare nothing named `ncmul`).
- `diff` applies the ordered product rule; `substitute` and `replace` keep the order. Products are flattened but never reordered, so `ncmul(a, b)` and `ncmul(b, a)` differ.
- Algebras with relations (`algebra`, `weyl_algebra`, …) use their own elements (`NCElement`) with rewriting to a normal form; `ncmul` is the plain, relation-free product (it is what `NCElement.to_expr` returns).

## Examples

### Basic examples

```python
e = parse('ncmul(a, b)')
e, to_mathematica(e)
```
```text
= (ncmul(a, b), 'a**b')
```

```python
parse('ncmul(a, b)') == parse('ncmul(b, a)')
```
```text
= False
```

### Scope

```python
x = symbol('x')
f, g = function('f', 1), function('g', 1)
diff(parse('ncmul(f(x), g(x))', symbols={'x': x}), x)
```
```text
= ncmul(f(x), diff[x](g(x))) + ncmul(diff[x](f(x)), g(x))
```

```python
from_mathematica('a ** b ** c')
```
```text
= ncmul(a, b, c)
```

## Related functions

[`mul`](mul.md) · [`algebra`](algebra.md) · [`NCElement`](NCElement.md) · [`diff`](diff.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

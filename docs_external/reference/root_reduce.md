# root_reduce

> `root_reduce(expr)`  
> expr with each algebraic subexpression replaced by one exact number.

*Module:* `wolfsymb.algebraic`

## Details

- An algebraic number comes back as a rational (degree 1), a radical `a + b sqrt(m)` or `a + b I sqrt(m)` (degree 2), or a single `root` of its minimal polynomial. Sums and products that mix symbols and algebraic numbers are reduced inside: the algebraic parts combine into one number. Nothing is reduced implicitly: unreduced arithmetic is cheaper and stays symbolic.
- Mathematica: `RootReduce`.

## Examples

### Basic examples

```python
root_reduce(root(x**2 - 2, 2) - parse('sqrt(2)'))
```
```text
= 0
```

```python
root_reduce(parse('1/(1 + sqrt(2))'))
```
```text
= sqrt(2) - 1
```

```python
root_reduce(root(x**3 - 2, 1)**2)
```
```text
= root(x^3 - 4, 1)
```

degree_limit caps the degree of the minimal polynomial that is computed; sqrt(2) + sqrt(3) has degree 4:


```python
root_reduce(parse('sqrt(2) + sqrt(3)'), degree_limit=2)
```
```text
= sqrt(2) + sqrt(3)
```

```python
root_reduce(parse('sqrt(2) + sqrt(3)'), degree_limit=4)
```
```text
= root(x^4 - 10*x^2 + 1, 4)
```

```ws
rootReduce(root(x^2 - 2, 2) - sqrt(2))
```
```text
0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `degree_limit` | int | `512` |  |

## Returns

expression

## Errors

- `E_UNSUPPORTED_DOMAIN`: the expression is not algebraic (a symbol, pi, exp(1), a non-rational power), the polynomial has no rational coefficients, the index is out of range, or a result would exceed the degree limit 512

## Related functions

[`minimal_polynomial`](minimal_polynomial.md) · [`root`](root.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)

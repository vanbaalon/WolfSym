# pi

> `pi`  
> the constant π.

*Module:* `wolfsymb`

## Details

- A `constant` node of the default context. L0 knows the exact values of the built-in functions at simple multiples of π that the rules cover (`sin(pi) = 0`, `exp(I*pi) = -1`).
- Numerical values come from `evaluate(..., backend="arb")` (certified balls).
- FacetIR `pi`, Mathematica `Pi`, LaTeX `\pi`, SymPy `pi`. The name is protected.

## Examples

### Basic examples

```python
pi**2 / 6
```
```text
= pi^2 / 6
```

```python
sin(pi), cos(pi), exp(I*pi)
```
```text
= (0, -1, -1)
```

### Scope

```python
evaluate(pi, backend='arb', digits=40).real
```
```text
= 3.141592653589793238462643383279502884197
```

```python
to_mathematica(pi*x), latex(pi*x)
```
```text
= ('Pi*x', '\\pi x')
```

### Properties and relations

```python
zeta_reduce(zeta(2))
```
```text
= pi^2 / 6
```

## Related functions

[`E`](E.md) · [`EulerGamma`](EulerGamma.md) · [`I`](I.md) · [`evaluate`](evaluate.md) · [`zeta`](zeta.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

# trig_factor

> `trig_factor(expr)`  
> sums of trigonometric and hyperbolic terms written as products.

*Module:* `wolfsymb`

## Details

- Mathematica: `TrigFactor`; script: `trigFactor`.
- Sums of two sines, cosines, tangents, cotangents (and hyperbolic versions) become products of functions of the half sum and half difference; `1 +- cos(x)` becomes twice a squared half angle; `sin(x)^2 - sin(y)^2` becomes `sin(x - y) sin(x + y)`; the polynomial factorisation of the kernel splits the rest. Every step is an identity.
- The result is a factored form, not always smaller: use `simplify` for the smallest form.

## Examples

### Basic examples

```python
trig_factor(sin(x) + sin(y))
```
```text
= 2 * cos(x / 2 - y / 2) * sin(x / 2 + y / 2)
```

```python
trig_factor(sin(x)**2 - sin(y)**2)
```
```text
= sin(x - y) * sin(x + y)
```

```python
trig_factor(1 - cos(x))
```
```text
= 2 * sin(x / 2)^2
```

```python
trig_factor(cosh(x) - cosh(y))
```
```text
= 2 * sinh(x / 2 - y / 2) * sinh(x / 2 + y / 2)
```

### Scope

```python
trig_factor(tan(x) + tan(y))
```
```text
= sin(x + y) / (cos(x) * cos(y))
```

```python
trig_factor(sin(x) + sin(2*x) + sin(3*x))
```
```text
= sin(2 * x) * (2 * cos(x) + 1)
```

```python
trig_factor(x*sin(x) + x*sin(y))
```
```text
= 2 * x * cos(x / 2 - y / 2) * sin(x / 2 + y / 2)
```

### Properties and relations

```python
trig_expand(trig_factor(sin(x) + sin(y)))
```
```text
= 2 * cos(x / 2)^2 * cos(y / 2) * sin(y / 2) + 2 * cos(x / 2) * cos(y / 2)^2 * sin(x / 2) + 2 * cos(x / 2) * sin(x / 2) * sin(y / 2)^2 + 2 * cos(y / 2) * sin(x / 2)^2 * sin(y / 2)
```

### Scripts

```ws
trigFactor(sin(x) + sin(y))
```
```text
2 * cos(x / 2 - y / 2) * sin(x / 2 + y / 2)
```

## Algorithms and credits

- **Sum to product and Pythagorean rules:** C. Fu, W. Zhong, Z. Zeng, *Automated and readable simplification of
  trigonometric expressions*, Math. Comput. Modelling 44 (2006) 1169-1177, rules TR5, TR6 (squares), TR9, TR10 (sums
  and differences of sines and cosines), TR5-TR7 for the tangent forms; the hyperbolic table is the one obtained by
  Osborn's rule (G. Osborn, *Mnemonic for hyperbolic formulae*, Math. Gazette 2 (1902) 189).
- **Polynomial factorisation** of the sum with the trigonometric calls as atoms: the kernel's multivariate
  factorisation over Q (FLINT).

## Related functions

[`trig_expand`](trig_expand.md) · [`trig_reduce`](trig_reduce.md) · [`trig_simplify`](trig_simplify.md) · [`factor`](factor.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)

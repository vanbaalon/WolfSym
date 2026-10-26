# hypergeom.hyper_family

> `hypergeom.hyper_family(upper, lower, z, regularized=False, argument=None)`  
> the declaration of pFq(upper; lower; z): a `Family` that generates the series, recurrence, θ-ODE, local exponents, rank and divisors.

*Module:* `wolfsymb.hypergeom`

## Details

- `Family.from_ratio(ratio, n, z, t0=..., parameters=...)` declares a user family by its term ratio term(n+1)/term(n) = R(n) κ z^m; a ratio that splits into linear factors is a pFq in λ κ z^m, and shifts of the declared parameters are contiguity shifts.
- Families stand for heads: the HG2 functions also accept hypergeometric2F1(...) etc. and `Family.head()` rebuilds the head.
- `F.coefficient(k)`, `F.series(N)`, `F.recurrence()`, `F.system()`, `F.divisors()`, `F.numeric(values, dps)` (mpmath, a non-certified comparator).

## Examples

### Basic examples

```python
F.series(3)
```
```text
= a * b * z / c + z^2 * (a^2 * b^2 / 2 + a^2 * b / 2 + a * b^2 / 2 + a * b / 2) / (c^2 + c) + 1
```

```python
F.recurrence()
```
```text
= Recurrence(c * n + n^2 + c + n c(n+1) = a * b + a * n + b * n + n^2 c(n))
```

```python
F.system().exponents
```
```text
= {0: [0, 1 - c], 1: [0, c - a - b], oo: [a, b]}
```

### Scope

```python
hyper_family([a, b], [c], z, regularized=True).coefficient(1)
```
```text
= a * b / (c * Gamma(c))
```

```python
hyper_family([a], [b], z, argument=1 - z).annihilator()
```
```text
= a * z^2 + theta^2 * (z - 1) + theta * (b * z + z^2 - 2 * z + 1)
```

```python
Family.from_ratio(-z**2/(4*(n + 1)*(n + s + 1)), n, z)
```
```text
= 0F1([]; [s + 1]; -z^2 / 4)
```

### Properties and relations

```python
[str(d) for d in F.divisors()][:5]
```
```text
= ['c ∈ ℤ≤0', 'a ∈ ℤ≤0', 'b ∈ ℤ≤0', 'a - c ∈ ℤ', 'a - 1 ∈ ℤ']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `regularized` | bool | `False` | True declares the regularized family pFq / prod Gamma(b_j) (finite at lower-parameter poles) |
| `argument` |  | `None` | the series argument X as an expression in the variable z (for example 1 - z or z^2); None (default): X = z. An expression passed as z is split into its variable and the argument |

## Related functions

[`hypergeom.annihilator`](hypergeom.annihilator.md) · [`hypergeometric2F1`](hypergeometric2F1.md) · [`hyper`](hyper.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)

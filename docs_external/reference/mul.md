# mul

> `mul(f1, f2, ...)`  
> the product of the factors in one step.
>
> `mul(iterable)`  
> the product of the items of a list, tuple or generator.

*Module:* `wolfsymb`

## Details

- One L0 normalisation of the whole product: numbers fold into the coefficient, equal bases combine (`x^a x^b → x^(a+b)`, `exp(a) exp(b) → exp(a+b)`), a zero factor gives 0.
- There is no distribution: `mul(2, x + y)` stays a product. Use `expand` to distribute.
- `mul()` is 1. Mathematica: `Times[f1, f2, ...]`.

## Examples

### Basic examples

```python
mul(x, y, x, 3)
```
```text
= 3 * x^2 * y
```

```python
mul(x + k for k in range(4))
```
```text
= x * (x + 1) * (x + 2) * (x + 3)
```

### Scope

```python
mul()
```
```text
= 1
```

```python
mul(exp(x), exp(y), 2)
```
```text
= 2 * exp(x + y)
```

### Properties and relations

```python
mul(2, x + y) == 2*(x + y)
```
```text
= True
```

```python
expand(mul(x + 1, x - 1))
```
```text
= x^2 - 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |

## Algorithms and credits

- The canonical order depends only on node kind, names, numeric values and structure (never on
  addresses, hash values or declaration order). Terms of a sum are sorted graded-lexicographically,
  highest total degree first (the graded orders of D. Cox, J. Little, D. O'Shea, *Ideals, Varieties,
  and Algorithms*, Springer).
- A cheap normal form applied by every constructor is the classical *automatic simplification* of
  computer algebra systems (J. S. Cohen, *Computer Algebra and Symbolic Computation: Elementary
  Algorithms*, A K Peters 2002).
- Exact numbers are pairs of reduced FLINT rationals (`fmpq`): [FLINT](https://flintlib.org),
  W. B. Hart et al.; integer radicands are split with FLINT's `fmpz_factor`.

## Related functions

[`add`](add.md) · [`canonical`](canonical.md) · [`expand`](expand.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

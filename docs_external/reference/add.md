# add

> `add(t1, t2, ...)`  
> the sum of the terms in one step.
>
> `add(iterable)`  
> the sum of the items of a list, tuple or generator.

*Module:* `wolfsymb`

## Details

- Builds the sum with one L0 normalisation: flattening, combining like terms and sorting happen once. Python's `sum()` adds one term at a time and is quadratic in the number of terms.
- Items may be expressions, Python ints or `Fraction`s; floats raise `ExactnessError`.
- `add()` is 0. The optional `context=` is used for numeric items when no expression fixes it.
- No expansion is done: `add` only applies L0 (see `canonical`). Mathematica: `Plus[t1, t2, ...]`.

## Examples

### Basic examples

```python
add(x, 2*y, 3, x)
```
```text
= 2 * x + 2 * y + 3
```

```python
add(x**k / (k + 1) for k in range(5))
```
```text
= x^4 / 5 + x^3 / 4 + x^2 / 3 + x / 2 + 1
```

### Scope

```python
add()
```
```text
= 0
```

```python
add([Fraction(1, 2), x])
```
```text
= x + 1/2
```

### Applications

Building a large sum in one step:


```python
s = add((x + k)**2 for k in range(2000))
term_count(s)
```
```text
= 2000
```

### Properties and relations

```python
add(x, y, z) == x + y + z
```
```text
= True
```

```python
add(x, 2*(x + y)) == 3*x + 2*y
```
```text
= True
```

### Possible issues

```python
# raises
add(x, 0.5)
```
```text
! ExactnessError: Python floats and complex numbers are not converted to exact numbers; use rational(p, q) or I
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

[`mul`](mul.md) · [`canonical`](canonical.md) · [`expand`](expand.md) · [`terms`](terms.md) · [`term_count`](term_count.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

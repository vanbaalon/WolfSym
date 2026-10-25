# merge_terms

> `merge_terms(e, indices, op="together")`  
> applies `op` to the sum of the chosen terms (indices into `e.args`) of a sum and rebuilds the sum.
>
> `merge_terms(e, indices, op, variable)`  
> for `apart` and `collect`.

*Module:* `wolfsymb`

## Details

- `op` is one of `together`, `cancel`, `factor`, `expand`, `factor_terms`, `apart`, `collect`; at least two distinct, in-range indices are required.
- `e.args` lists a sum's constant first (if nonzero), then its terms in canonical order.
- L0 caveat (ADR-003): a numeric multiple of a sum is flattened into the enclosing sum, so `factor_terms` on a subset of a larger sum gives back the original terms (a neutral move).

## Examples

### Basic examples

```python
e = z + 1/x + 1/y
e.args
```
```text
= [z, 1 / x, 1 / y]
```

```python
merge_terms(e, [1, 2])
```
```text
= z + (x + y) / (x * y)
```

### Scope

```python
merge_terms(x**2 + 2*x + 1 + y, [0, 1, 2], 'factor')
```
```text
= (x + 1)^2 + y
```

### Possible issues

A numeric multiple of a sum is flattened back (neutral move):


```python
merge_terms(2*x + 4*y + z, [0, 1], 'factor_terms')
```
```text
= 2 * x + 4 * y + z
```

```python
# raises: at least two terms
merge_terms(z + 1/x, [0])
```
```text
! UnsupportedDomainError: merge_terms: choose at least two terms
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |

## Related functions

[`apply_op`](apply_op.md) · [`apply_action`](apply_action.md) · [`default_actions`](default_actions.md) · [`factor_terms`](factor_terms.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)

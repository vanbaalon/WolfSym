# root_sum_explicit

> `root_sum_explicit(expr)`  
> expr with its rootSum terms written explicitly where possible.
>
> `root_sum_explicit(expr, max_leaves=600)`  
> explicit forms only up to that leaf count.

*Module:* `wolfsymb`

## Details

- Factors of p over Q of degree 1 are replaced by their root (exactly equal).
- A form c(t) log(S(t, x)) is converted with Rioboo's algorithm to real logarithms and arctangents of polynomials, continuous on the real line, when the roots have radicals (degree ≤ 2, pure cubics, quartics splitting over a real quadratic or biquadratic field). This real form has the same derivative and differs from the rootSum by a locally constant function.

## Examples

### Basic examples

```python
root_sum_explicit(root_sum(t**3 + 2, log(x - t)/(3*t**2), t))
```
```text
= 2^(1/3) * sqrt(3) * atan(sqrt(3) * (2^(2/3) * x - 1) / 3) / 6 - 2^(1/3) * log(x^2 - 2^(1/3) * x + 2^(2/3)) / 12 + 2^(1/3) * log(x + 2^(1/3)) / 6
```

```python
root_sum_explicit(root_sum(t**2 - 2, t*log(x - 2*t), t))
```
```text
= sqrt(2) * log(x - 2 * sqrt(2)) - sqrt(2) * log(x + 2 * sqrt(2))
```

### Options

```python
root_sum_explicit(root_sum(t**4 + 1, t*log(x - t), t), max_leaves=40)
```
```text
= rootSum(t^4 + 1, t * log(x - t), t)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_leaves` | int | `600` | largest leaf count of an explicit form that replaces a rootSum term (default 600); a longer explicit form is not used and the rootSum stays. |

## Returns

An expression; rootSum terms without a compact explicit form are kept.

## Related functions

[`root_sum`](root_sum.md) · [`integrate`](integrate.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md) · [Integration, summation and elliptic integrals](guide-integration.md)

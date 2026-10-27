# harmonic_number

> `harmonic_number(n, r=None)`  
> H_n or generalized H_n^(r).

*Module:* `wolfsymb`

## Details

- Python and scripts evaluate finite rational sums for integer 0<=n<=100000 and integer |r|<=32. Native L0 folds n<=64; larger sums are explicit constructor work. Other inputs retain an exact head.
- Negative integer orders down to -32 reduce to Bernoulli polynomials; order zero is n. Complex continuation uses digamma at r=1, and deflated Hurwitz-zeta differences near r=1.
- d/dn is implemented; general order derivatives remain formal. Taylor series in n and order expansions at r=1 are supported. Principal branch in n+1; negative integer n may be singular.

## Examples

### Basic examples

```ws
harmonicNumber(5)
```
```text
137/60
```

```python
harmonic_number(5), harmonic_number(5, 2)
```
```text
= (137/60, 5269/3600)
```

```python
series(harmonic_number(x),x,0,3)
```
```text
= x * zeta(2) - x^2 * zeta(3) + x^3 * zeta(4) + O(x^4)
```

```python
evaluate(harmonic_number(rational(2,3),1+rational(1,10**40)),backend="arb",digits=50)
```
```text
= 0.75898124911494438820417127343728930917080549803458
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `r` |  | `None` |  |

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)

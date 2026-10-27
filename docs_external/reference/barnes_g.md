# barnes_g

> `barnes_g(z)`  
> Entire Barnes G, G(1)=1 and G(z+1)=Gamma(z)G(z).

*Module:* `wolfsymb`

## Details

- Native exact nonpositive integer zeros and positive integer values through 32. Other values use certified acb_barnes_g.
- The derivative uses G times a digamma expression. At nonpositive integers this representation has removable singularities: use series to evaluate derivatives there.
- Taylor series at regular arguments; recurrence handles zero centers 0,-1,...,-32. log(barnes_g(z)) is the principal logarithm of G, not an analytically continued log-G.

## Examples

### Basic examples

```ws
barnesG(5)
```
```text
12
```

```python
barnes_g(5)
```
```text
= 12
```

```python
series(barnes_g(x),x,0,2)
```
```text
= x + x^2 * (EulerGamma + log(2 * pi) / 2 - 1/2) + O(x^3)
```

```python
evaluate(barnes_g(rational(2,3)+I/5),backend="arb",digits=50)
```
```text
= 0.80747193401723448340072906868411303030759704701053 + 0.18681097547074773237546903221766014610913897164198*I
```

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)

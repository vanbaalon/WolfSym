# hyperelliptic.reduce

> `hyperelliptic.reduce(R, s, x)`  
> (G, B, extras): R/√s = d(G√s) + Σ B[i] x^i/√s + Σ A_j/q_j/√s, deg s ≥ 5.

*Module:* `wolfsymb.hyperelliptic`

## Details

- The unknowns are the coefficients of G (denominators the poles of R, one order lower), of the basis x^i, i < deg s − 1 (i < g holomorphic, g ≤ i < 2g second kind, i = 2g the third kind at the two points at infinity for even degree) and of the numerators of the simple poles prime to s; exact linear algebra, the identity is checked. G√s is therefore always a correct closed-form part; `integrate` returns it with the remaining classes as unevaluated `integral(f, t, x0, x)` nodes (x0 the sample point), except when the class is a multiple of the logarithmic differential d log(A + B√s) of a Pell-Abel unit (A² − B²s constant, found by the continued fraction of √s in Q((1/x))), which is returned as a logarithm.
- Odd parts of an even radicand are integrated through u = x² (genus 1 for deg 6).

## Examples

### Basic examples

```python
hyperelliptic.reduce(x**9, x**6 + x + 1, x)
```
```text
= (x^4 / 7, {3: -4/7, 4: -9/14}, [])
```

```python
integrate(diff(sqrt(x**5 + x + 1)/(x**2 + 1), x), x)
```
```text
= sqrt(x^5 + x + 1) / (x^2 + 1)
```

```python
integrate((8*x**2 + 4)/sqrt((x**2 + 1)*(x**4 + x**2 + 2)), x)  # 2 log(A + x √s)
```
```text
= 2 * log(x^4 + x^2 + x * sqrt((x^4 + x^2 + 2) * (x^2 + 1)) + 1)
```

### Scope

```python
integrate(1/sqrt(x**5 + x + 1), x)
```
```text
= integral(1 / sqrt(t^5 + t + 1), t, 1/3, x)
```

## Related functions

[`integrate`](integrate.md) · [`algint.integrate_algebraic`](algint.integrate_algebraic.md) · [`hyperelliptic.numeric_value`](hyperelliptic.numeric_value.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

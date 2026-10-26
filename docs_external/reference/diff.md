# diff

> `diff(f, x)`  
> the exact derivative ∂f/∂x.
>
> `diff(f, x, n)`  
> the n-th derivative ∂ⁿf/∂xⁿ (all orders computed at once).

*Module:* `wolfsymb`

## Details

- `x` must be a symbol (`UnsupportedDomainError` otherwise); `n = 0` returns f. Mathematica: `D[f, x]`, `D[f, {x, n}]`.
- First derivatives are computed bottom-up over the shared expression graph (forward mode): each distinct subexpression is differentiated once, so the cost is linear in the size of the DAG, not of the printed tree.
- For n ≥ 2 all orders 0…n are propagated together: Leibniz' rule for products, and for bᵉ, exp, log, sin and cos the recurrences from their first-order ODEs (b h' = e b' h, h' = u' h, u h' = u', s' = u' c, c' = −u' s). Other nodes fall back to repeated first derivatives. The results are compact, like Mathematica's `D[f, {x, n}]`.
- Built-in rules: the elementary functions, Γ' = Γ ψ, ∂ₓ polygamma(m, x) = polygamma(m+1, x); η-functions (∂η_w = −Σⱼ sⱼ η_{w+eⱼ}, twist kept), harmonic and multiple polylogarithms. A user function (`function`) gives a derivative head: printed `diff[x](f(x))` at a symbol argument and `f'(x^2)` at another argument (FacetIR Strict `fderiv(f, seq(1), x^2)`, Mathematica `Derivative[1][f][x^2]`); so does `zeta` (no closed form for ζ').
- Noncommutative products (`ncmul`) use the ordered product rule.
- The result is in L0 form, not simplified: apply `together`, `expand` or `simplify` as needed.

## Definition

$\dfrac{d^n}{dx^n}(fg) = \sum_{j=0}^{n}\binom{n}{j} f^{(j)} g^{(n-j)}$; for $h = e^{u}$: $h^{(k+1)} = \sum_{j=0}^{k}\binom{k}{j} u^{(j+1)} h^{(k-j)}$.

## Examples

### Basic examples

```python
diff(sin(x) * exp(x**2), x)
```
```text
= 2 * x * exp(x^2) * sin(x) + cos(x) * exp(x^2)
```

```python
diff(x**a * log(x), x)
```
```text
= a * x^(a - 1) * log(x) + x^(a - 1)
```

```python
diff(exp(x) * sin(x), x, 6)
```
```text
= -8 * cos(x) * exp(x)
```

### Scope

User functions give derivative heads (the chain rule is applied):


```python
f = function('f', 1)
diff(f(x**2), x, 2)
```
```text
= 4 * x^2 * f''(x^2) + 2 * f'(x^2)
```

```python
diff(gamma(x), x)
```
```text
= Gamma(x) * polygamma(0, x)
```

```python
diff(polygamma(1, x), x)
```
```text
= polygamma(2, x)
```

```python
diff(acosh(x), x)
```
```text
= 1 / (sqrt(x - 1) * sqrt(x + 1))
```

Special functions of the η / polylogarithm families:


```python
diff(eta(u, 2, -1), u)
```
```text
= -eta(u, 2, -2) - 2 * eta(u, 3, -1)
```

```python
diff(hpl(x, 1, 0), x)
```
```text
= log(x) / (1 - x)
```

### Properties and relations

diff(f, x, n) agrees with n repeated first derivatives:


```python
together(diff(log(1 + x**2), x, 3) - diff(diff(diff(log(1 + x**2), x), x), x))
```
```text
= 0
```

Taylor coefficients: derivatives_at uses one series expansion instead


```python
derivatives_at(exp(sin(x)), x, 0, 4)
```
```text
= [1, 1, 1, 0, -3]
```

### Possible issues

```python
# raises: the variable must be a symbol
diff(sin(x), x + 1)
```
```text
! UnsupportedDomainError: diff: the variable must be a symbol
```

```python
# raises: zeta indices are constants
diff(zeta(3, x), x)
```
```text
! UnsupportedDomainError: diff: the indices of 'zeta' are integer constants
```

### Scripts

```ws
diff[x](sin(x) exp(x^2))
diff[x : 2](x^4)
diff(x^3, x)
```
```text
2 * x * exp(x^2) * sin(x) + cos(x) * exp(x^2)
12 * x^2
3 * x^2
```

## Algorithms and credits

- Automatic differentiation (forward and reverse mode, Taylor propagation): A. Griewank,
  A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
  2nd ed., SIAM (2008), [doi:10.1137/1.9780898717761](https://doi.org/10.1137/1.9780898717761).
- The n-th order recurrences are the univariate Taylor propagation rules (Griewank–Walther, ch. 13) written for derivatives.

## Related functions

[`gradient`](gradient.md) · [`jacobian`](jacobian.md) · [`hessian`](hessian.md) · [`derivatives_at`](derivatives_at.md) · [`series`](series.md) · [`function`](function.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)

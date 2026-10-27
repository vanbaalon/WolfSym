# summation.closed_sum

> `summation.closed_sum(f, k, a, b)`  
> Σ_{k=a}^{b} f in closed form, with symbolic a, b or b = oo.
>
> `summation.closed_sum(f, k, a, b, assume="n > 1")`  
> with conditions on the parameters for the convergence of summation theorems.

*Module:* `wolfsymb.summation`

## Details

- Summands: polynomials (Faulhaber, by exact interpolation); geometric terms c rᵏ and polynomials times them; alternating sums; rational functions by partial fractions and polygamma, with polygamma at integers and half-integers in closed form (ζ(2j) by Bernoulli numbers, harmonic sums) and polygamma(1, 1/4) as π² + 8 Catalan.
- Hypergeometric terms (t(k + 1)/t(k) rational in k: factorials, binomials, pochhammer, Γ, cᵏ): c pFq(a; b; X) after normalising the start, closed by Chu-Vandermonde, Gauss, Kummer, Pfaff-Saalschütz, Dixon or Dougall when their preconditions are decided, else the pFq head. Finite sums with a symbolic bound: Gosper's algorithm; definite sums Σ_k F(n, k) with natural boundaries: Zeilberger's algorithm with Petkovšek's Hyper.
- Multisection with roots of unity for summands in m k (binomial(n, 3k)), written in real polar form; sums that terminate by parity are summed to infinity or split by parity (piecewise below a threshold).
- Infinite sums must converge: a rational summand needs deg(den) ≥ deg(num) + 2 (or residues summing to 0), a numeric geometric ratio |r| < 1 (a symbolic ratio gives the value, as Mathematica). Otherwise UnsupportedDomainError says why (the sum diverges, a pole at k = ..., no closed form).
- Every hypergeometric closed form is checked, exactly at several values of the bound or numerically.
- In scripts: `sum[k : a .. b](f)` with a symbolic or infinite bound calls it; Python has no `sum` export (Python's builtin sum adds lists), so call `wolfsymb.summation.closed_sum` or `run("sum[k : 1 .. n](k^2)")`. binomial, factorial and pochhammer are script functions; in Python build them with `parse("binomial(n, k)")` or use gamma.

## Examples

### Basic examples

```python
closed_sum(k**2, k, 1, n)
```
```text
= n^3 / 3 + n^2 / 2 + n / 6
```

```python
closed_sum(k*2**k, k, 1, n)
```
```text
= 2^(n + 1) * n - 2^(n + 1) + 2
```

```python
closed_sum(1/k**2, k, 1, oo)
```
```text
= pi^2 / 6
```

### Scope

```python
closed_sum((-1)**k/(2*k + 1)**2, k, 0, oo)
```
```text
= Catalan
```

```python
closed_sum(parse('binomial(n, k)')**2, k, 0, n)
```
```text
= factorial(2 * n) / factorial(n)^2
```

```python
closed_sum(parse('(-1)^k binomial(2 n, k)^3'), k, 0, 2*n)
```
```text
= (-1)^n * factorial(3 * n) / factorial(n)^3
```

```python
closed_sum(parse('binomial(n, 3 k)'), k, 0, oo)
```
```text
= (2^n + 2 * cos(pi * n / 3)) / 3
```

```python
closed_sum(k*gamma(k + 1), k, 0, n)
```
```text
= factorial(n + 1) - 1
```

```python
closed_sum(1/(k**2 + a**2), k, 1, oo)
```
```text
= (pi * a * coth(pi * a) / 2 - 1/2) / a^2
```

### Options

```python
F = parse('pochhammer(a, k) pochhammer(b, k)/(pochhammer(c, k) factorial(k))')
closed_sum(F, k, 0, oo)
```
```text
= hypergeometric2F1(a, b, c, 1)
```

```python
F = parse('pochhammer(a, k) pochhammer(b, k)/(pochhammer(c, k) factorial(k))')
closed_sum(F, k, 0, oo, assume='c > a + b')
```
```text
= Gamma(c) * Gamma(c - a - b) / (Gamma(c - a) * Gamma(c - b))
```

### Possible issues

```python
try:
    closed_sum(1/k, k, 1, oo)
except Exception as err:
    print(err)
```
```text
the sum diverges (the summand decays more slowly than 1/k^2)
```

### Scripts

```ws
sum[k : 1 .. n](k^2)
sum[k : 0 .. inf](binomial(n, 3 k))
sum[k : 0 .. n](binomial(n, k)^2)
```
```text
n^3 / 3 + n^2 / 2 + n / 6
(2^n + 2 * cos(pi * n / 3)) / 3
factorial(2 * n) / factorial(n)^2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assume` |  | `None` | conditions on the parameters (a string such as "c > a + b" or comparison expressions); they decide the convergence conditions of the summation theorems (Gauss: Re(c − a − b) > 0). Without it, symbols declared positive are used. |

## Errors

- `E_UNSUPPORTED_DOMAIN`: the sum diverges, has a pole in the range, or has no closed form here

## Algorithms and credits

- R. W. Gosper, "Decision procedure for indefinite hypergeometric summation", PNAS 75 (1978) 40-42.
- D. Zeilberger, "The method of creative telescoping", J. Symbolic Comput. 11 (1991) 195-204; M. Petkovšek,
  "Hypergeometric solutions of linear recurrences with polynomial coefficients", J. Symbolic Comput. 14 (1992) 243-264;
  M. Petkovšek, H. S. Wilf, D. Zeilberger, *A = B*, A K Peters (1996).
- Summation theorems: W. N. Bailey, *Generalized Hypergeometric Series* (1935); NIST DLMF §15.4, §16.4.

## Related functions

[`sum`](sum.md) · [`summation.closed_product`](summation.closed_product.md) · [`hyper_simplify`](hyper_simplify.md) · [`polygamma`](polygamma.md) · [`Catalan`](Catalan.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

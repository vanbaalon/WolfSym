# search

> `search(query, limit=10)`  
> the functions ranked by a full-text match: names and aliases first, then summaries, usage, details, options and conventions; [(name, summary)].

*Module:* `wolfsymb`

## Details

- An exact name or alias (including Mathematica names) ranks first. The rest is ranked by BM25 over names, summaries, usage forms, guide sections, details and option texts, with word stems (plurals, -ing, -ed), a few synonyms (`ode` → dsolve, `logarithm` → log, `antiderivative` → integrate, `taylor` → series) and typo-tolerant matching of single words.
- Results that cover all query words rank higher; module-qualified helpers and classes come after the plain functions.
- The same ranking answers the REPL's `?? words`, `wolfsymb help --search WORDS` and the MCP server's `search` tool.

## Examples

### Basic examples

```python
search('natural logarithm', 3)
```
```text
= [('log', 'the natural logarithm (principal branch, cut along (−∞, 0]).'), ('logIntegral', 'the logarithmic integral li(z) = Ei(log z) = PV∫₀ᶻ dt/log t.'), ('polyLog', 'the polylogarithm Li_s(z) = Σ_{k≥1} zᵏ/kˢ, order first; polyLog(2, z) is the dilogarithm.')]
```

```python
search('elliptic integral third kind', 3)
```
```text
= [('ellipticPi', 'The elliptic integral of the third kind Π(n; φ|m).'), ('ellipticK', 'the complete elliptic integral of the first kind, parameter m.'), ('ellipticF', 'The incomplete elliptic integrals F(φ|m) and E(φ|m), parameter m = k².')]
```

### Scope

```python
search('Integrate', 1)  # a Mathematica name
```
```text
= [('integrate', 'Antiderivative or definite integral of f in x; every result is checked before it is returned.')]
```

```python
search('taylor', 2)
```
```text
= [('taylorCoefficient', 'the coefficient of (x - a)^n in the Taylor series of e at x = a.'), ('seriesCoefficient', 'the coefficient of (x - a)^n in the Taylor expansion of e about x = a.')]
```

```python
search('besel', 2)  # a typo
```
```text
= [('besselJ', 'Bessel functions of the first and second kind.')]
```

### Options

```python
search('bessel', limit=1)
```
```text
= [('besselJ', 'Bessel functions of the first and second kind.')]
```

### Scripts

```ws
search("bessel")
```
```text
{besselJ: Bessel functions of the first and second kind., special_values: Rewrites every subexpression with a tabulated exact value (zeta, polylog, Bessel, Gamma, elliptic, trig)., besselint.holonomicAntiderivative: Antiderivatives of Bessel, Airy, elliptic K/E, Legendre and pFq kernels that stay in their own module., besselint.mellinIntegral: Mellin transforms of Bessel functions over (0, ∞) with their convergence conditions., telescoping.holonomicODE: The parameter ODE of a definite integral of a holonomic integrand (Bessel, Airy, K, E, pFq kernels)., airyAi: the Airy functions (entire)., erf: the error function 2/√π ∫₀ᶻ e^(−t²) dt (entire)., expIntegralEi: the exponential integral Ei(z) = −PV∫_{−z}^∞ e^(−t)/t dt., kovacic: Kovacic's algorithm: a basis of Liouvillian solutions of a second-order linear ODE with rational coefficients, or a proof that there is none., inverse_laplace_transform: the inverse Laplace transform (Mathematica's InverseLaplaceTransform).}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `limit` | int | `10` | Maximum number of (name, summary) pairs returned, best first (default 10). |

## Related functions

[`help`](help.md) · [`names`](names.md) · [`info`](info.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

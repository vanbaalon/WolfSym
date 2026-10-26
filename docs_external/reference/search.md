# search

> `search(query, limit=10)`  
> the functions ranked by a full-text match: names and aliases first, then summaries, usage, details, options and conventions; [(name, summary)].

*Module:* `wolfsymb`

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
{besselJ: Bessel functions of the first and second kind., airyAi: the Airy functions (entire)., erf: the error function 2/√π ∫₀ᶻ e^(−t²) dt (entire)., expIntegralEi: the exponential integral Ei(z) = −PV∫_{−z}^∞ e^(−t)/t dt., help: Prints help on a function, a glob of names, or (for other objects) Python's help., ellipticK: the complete elliptic integral of the first kind, parameter m., samplePlot: sample f with the core evaluator (257 points, Arb) into an offline plot., hypergeometric0F1: the confluent hypergeometric limit function ₀F₁(; b; z) = Σ zᵏ/((b)ₖ k!)., hyper_simplify: Special cases of hypergeometric functions with checked preconditions., dsolve: the general solution of an ordinary differential equation (eq is an expression = 0 or a pair (lhs, rhs)).}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `limit` | int | `10` |  |

## Related functions

[`help`](help.md) · [`names`](names.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

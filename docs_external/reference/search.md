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
= [('log', 'the natural logarithm (principal branch, cut along (−∞, 0]).'), ('power_expand', '(x y)^p → x^p y^p, (x^a)^p → x^(a p), log(x y) → log x + log y: identities valid for positive quantities.'), ('polygamma', 'the polygamma function ψ⁽ᵐ⁾(z) = dᵐ⁺¹ log Γ(z)/dzᵐ⁺¹; polygamma(0, z) is the digamma ψ(z).')]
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
{besselJ: Bessel functions of the first and second kind., airyAi: the Airy functions (entire)., erf: the error function 2/√π ∫₀ᶻ e^(−t²) dt (entire)., expIntegralEi: the exponential integral Ei(z) = −PV∫_{−z}^∞ e^(−t)/t dt., help: Prints help on a function, a glob of names, or (for other objects) Python's help., ellipticK: the complete elliptic integral of the first kind, parameter m., samplePlot: sample f with the core evaluator (257 points, Arb) into an offline plot.}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `limit` | int | `10` |  |

## Related functions

[`help`](help.md) · [`names`](names.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

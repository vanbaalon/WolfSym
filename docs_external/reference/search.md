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
= [('log', 'the natural logarithm (principal branch, cut along (−∞, 0]).'), ('hpl', 'the harmonic polylogarithm H(m₁,…,m_k; x) as an expression (letters −1, 0, 1).'), ('mpl', "Goncharov's multiple polylogarithm G(a₁,…,a_n; y) as an expression.")]
```

```python
search('elliptic integral third kind', 3)
```
```text
= [('ellipticPi', 'The elliptic integral of the third kind Π(n; φ|m).'), ('ellipticK', 'the complete elliptic integral of the first kind, parameter m.'), ('ellipticF', 'The incomplete elliptic integrals F(φ|m) and E(φ|m), parameter m = k².')]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `limit` | int | `10` |  |

## Related functions

[`help`](help.md) · [`names`](names.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

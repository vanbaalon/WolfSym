# telescoping.ellipticMoment

> `telescoping.ellipticMoment(g, x, kind="K")`  
> ∫₀¹ g(x) K(x²) dx (or E with kind="E") for a polynomial g, exactly.

*Module:* `wolfsymb.telescoping`

## Details

- K(m) = ∫₀¹ dt/√((1 − t²)(1 − m t²)) is inserted and the order of integration swapped; the inner integral is elementary, the outer one is done by hyperlogarithms: ∫₀¹ K(k²) dk = 2G, ∫₀¹ k K(k²) dk = 1, ∫₀¹ E(k²) dk = 1/2 + G (G = `Catalan`).

## Examples

### Basic examples

```python
ellipticMoment(1, x)
```
```text
= 2 * Catalan
```

```python
ellipticMoment(x, x)
```
```text
= 1
```

### Options

```python
ellipticMoment(1, x, kind='E')
```
```text
= Catalan + 1/2
```

```python
ellipticMoment(x, x, kind='E')
```
```text
= 2/3
```

### Properties and relations

```python
integrate(ellipticK(x**2), x, 0, 1)
```
```text
= 2 * Catalan
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `kind` | str | `'K'` | "K" (default) for the first kind, "E" for the second kind |

## Related functions

[`ellipticK`](ellipticK.md) · [`Catalan`](Catalan.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

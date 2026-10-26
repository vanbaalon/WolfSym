# hyperint.toHyperlogs

> `hyperint.toHyperlogs(f, x, sample=None)`  
> f on (0, 1) as {word: rational coefficient} meaning Σ R(x) G(word; x).

*Module:* `wolfsymb.hyperint`

## Details

- Words are tuples of letters (singularities of the integrand): log(1 − x) = G(1; x), log x = G(0; x), products by the shuffle product. Raises `hyperint.NotReducible` when a letter cannot be found.

## Examples

### Basic examples

```python
toHyperlogs(log(1 - x)/x, x)
```
```text
= {(1,): 1 / x}
```

```python
toHyperlogs(log(x)*log(1 - x)/x, x)
```
```text
= {(0, 1): 1 / x, (1, 0): 1 / x}
```

### Options

```python
toHyperlogs(log(1 + x)/(1 + x), x, sample=None)
```
```text
= {(-1,): 1 / (x + 1)}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `sample` |  | `None` | parameter values that decide branches and signs (None: parameter-free) |

## Related functions

[`hyperint.hyperlogIntegrate`](hyperint.hyperlogIntegrate.md) · [`hyperint.hyperlogValue`](hyperint.hyperlogValue.md) · [`mpl`](mpl.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

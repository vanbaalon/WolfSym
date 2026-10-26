# hypergeom.fast.fast_reference

> `fast_reference(kind, params, z, digits=30)`  
> Arb values of every point (relative radius ≤ 10^-digits), rounded to double: the oracle of H-B01.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- hyper_fast with fallback='reference': every point by Arb at a relative radius ≤ 10^−digits, midpoints rounded to double (status `arb`). Used as the oracle of the fast-path benchmarks.

## Examples

### Basic examples

```python
ref = fast_reference('2f1', (1/3, 1/2, 5/4), np.array([0.5 + 0.866j]), digits=25)
ref.values, ref.counts()
```
```text
= (array([1.00832578+0.14147545j]), {'fast': 0, 'arb': 1, 'inexact': 0, 'nonfinite': 0, 'unsupported': 0})
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)

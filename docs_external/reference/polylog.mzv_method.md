# polylog.mzv_method

> `polylog.mzv_method(words, digits=30)`  
> the evaluator `method="auto"` chooses for a batch, with both predicted costs.

*Module:* `wolfsymb.polylog`

## Details

- Returns a dict with the chosen method ('holder' or 'akhilesh') and both predicted costs; nothing is evaluated.
- Akhilesh's double tails win at high precision, Hölder convolution at low precision and depth.

## Examples

### Basic examples

```python
polylog.mzv_method([(5, 3)], digits=100)
```
```text
= {'method': 'akhilesh', 'cost_holder': 291740.625, 'cost_akhilesh': 158505.76977539062}
```

```python
polylog.mzv_method([(5, 3)], digits=5000)
```
```text
= {'method': 'holder', 'cost_holder': 182502582.5, 'cost_akhilesh': 639183052.1837305}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`polylog.mzv`](polylog.mzv.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

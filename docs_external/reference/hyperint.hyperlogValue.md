# hyperint.hyperlogValue

> `hyperint.hyperlogValue(word)`  
> the shuffle-regularised value G(word; 1) as an exact expression.

*Module:* `wolfsymb.hyperint`

## Details

- Words over the letters 0 and 1 give multiple zeta values (G(0, 0, 1; 1) = −ζ(3)); letters −1 give alternating sums; other letters dilogarithm values or mpl(1, …).

## Examples

### Basic examples

```python
hyperlogValue((0, 0, 1))
```
```text
= -zeta(3)
```

```python
hyperlogValue((0, 1))
```
```text
= -zeta(2)
```

```python
hyperlogValue((0, -1))
```
```text
= -mzv(-2)
```

## Related functions

[`hyperint.toHyperlogs`](hyperint.toHyperlogs.md) · [`mpl`](mpl.md) · [`mzv`](mzv.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

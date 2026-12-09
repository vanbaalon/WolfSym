# mzv_motivic.zeta_sv_numeric

> `zeta_sv_numeric(e, digits=30)`  
> the value of e (zetaSV and MZVs), a certified Arb ball.

*Module:* `wolfsymb.mzv_motivic`

## Examples

### Basic examples

```python
zeta_sv_numeric(zeta_sv(5, 3))
```
```text
= -12.4644616614786931872248013876
```

```python
zeta_sv_numeric(zeta_sv(3, 5, 3), digits=50)
```
```text
= -15.068385576400315317799249996873143669769708488966
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`mzv_motivic.zeta_sv_expand`](mzv_motivic.zeta_sv_expand.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

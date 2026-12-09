# mzv_motivic.to_zeta_sv

> `to_zeta_sv(e)`  
> e (a polynomial in MZVs, weight-0 symbols as coefficients) in the single-valued basis: products of zetaSV(g), g the odd-weight Data Mine generators.

*Module:* `wolfsymb.mzv_motivic`

## Details

- An exact linear solve weight by weight; an expression outside the single-valued algebra (π², ζ(5,3) alone, …) raises E_NOT_SINGLE_VALUED.

## Examples

### Basic examples

```python
to_zeta_sv(4 * zeta(3)**2 + 6 * zeta(7))
```
```text
= zetaSV(3)^2 + 3 * zetaSV(7)
```

```python
to_zeta_sv(zeta_sv_expand(zeta_sv(3, 5, 3)))
```
```text
= 299 * zetaSV(11) / 2 - 5 * zetaSV(3)^2 * zetaSV(5) / 2 - 2 * zetaSV(5, 3, 3)
```

### Scope

```python
to_zeta_sv(symbol('x') * zeta(3))
```
```text
= x * zetaSV(3) / 2
```

### Possible issues

```python
# raises E_NOT_SINGLE_VALUED
to_zeta_sv(zeta(5, 3))
```
```text
! UnsupportedDomainError: to_zeta_sv: the expression is not single-valued (weight 8)
```

## Related functions

[`mzv_motivic.is_single_valued`](mzv_motivic.is_single_valued.md) · [`mzv_motivic.zeta_sv_expand`](mzv_motivic.zeta_sv_expand.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

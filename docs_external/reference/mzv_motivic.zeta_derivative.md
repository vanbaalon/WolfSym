# mzv_motivic.zeta_derivative

> `zeta_derivative(e, r)`  
> Brown's derivation ∂_r (r odd ≥ 3), "the derivative with respect to ζ(r)": an MZV expression of weight (weight − r).

*Module:* `wolfsymb.mzv_motivic`

## Details

- ∂_r(e) is the ζ(r) component of the infinitesimal coaction D_r(e); in the f-alphabet it strips a leading f_r. It is a derivation, kills ζ(2) and satisfies ∂_r ζ(r) = 1.
- Canonical for r ≤ 9; from r = 11 on it depends on the basis of the Lie coalgebra L_r (here the Data Mine generators).

## Examples

### Basic examples

```python
zeta_derivative(zeta(5, 3), 5)
```
```text
= -5 * zeta(3)
```

```python
zeta_derivative(zeta(3) * zeta(5), 3)
```
```text
= zeta(5)
```

```python
zeta_derivative(zeta(3, 5, 3), 3)
```
```text
= zeta(5, 3)
```

## Algorithms and credits

F. Brown, *Mixed Tate motives over Z*, Ann. of Math. 175 (2012), [arXiv:1102.1312](https://arxiv.org/abs/1102.1312);
F. Brown, *On the decomposition of motivic multiple zeta values* (2012), [arXiv:1102.1310](https://arxiv.org/abs/1102.1310);
A. B. Goncharov, *Galois symmetries of fundamental groupoids and noncommutative geometry*, Duke Math. J. 128 (2005).

## Related functions

[`mzv_motivic.zeta_coaction`](mzv_motivic.zeta_coaction.md) · [`mzv_motivic.zeta_f_alphabet`](mzv_motivic.zeta_f_alphabet.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

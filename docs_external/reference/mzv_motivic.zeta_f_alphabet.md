# mzv_motivic.zeta_f_alphabet

> `zeta_f_alphabet(e)`  
> Brown's f-alphabet image φ(e) = Σ c f2^k fWord(a1, …, an).

*Module:* `wolfsymb.mzv_motivic`

## Details

- φ(ζ(2n+1)) = fWord(2n+1), φ(ζ(2)) = f2, φ(ξ) = Σ_r f_r φ(∂_r ξ), multiplicative on the Data Mine generators (products of words are shuffles); the pure f2 term of even-weight generators is chosen 0.
- Mathematica: `FWord[a1, ...]` and `FTwo` (f2).

## Examples

### Basic examples

```python
zeta_f_alphabet(zeta(5, 3))
```
```text
= -5 * fWord(5, 3)
```

```python
zeta_f_alphabet(zeta(3, 5, 3))
```
```text
= 299 * fWord(11) / 2 - 5 * fWord(3, 5, 3)
```

## Algorithms and credits

F. Brown, *Mixed Tate motives over Z*, Ann. of Math. 175 (2012), [arXiv:1102.1312](https://arxiv.org/abs/1102.1312);
F. Brown, *On the decomposition of motivic multiple zeta values* (2012), [arXiv:1102.1310](https://arxiv.org/abs/1102.1310);
A. B. Goncharov, *Galois symmetries of fundamental groupoids and noncommutative geometry*, Duke Math. J. 128 (2005).

## Related functions

[`mzv_motivic.from_f_alphabet`](mzv_motivic.from_f_alphabet.md) · [`mzv_motivic.zeta_derivative`](mzv_motivic.zeta_derivative.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

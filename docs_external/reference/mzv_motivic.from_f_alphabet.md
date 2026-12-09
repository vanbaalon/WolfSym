# mzv_motivic.from_f_alphabet

> `from_f_alphabet(f)`  
> an expression in f2 and fWord(...) back to MZVs (the inverse of zeta_f_alphabet).

*Module:* `wolfsymb.mzv_motivic`

## Examples

### Basic examples

```python
from_f_alphabet(zeta_f_alphabet(zeta(3, 5, 3)))
```
```text
= pi^6 * zeta(5) / 189 - pi^4 * zeta(7) / 15 - 15 * pi^2 * zeta(9) + zeta(5, 3) * zeta(3) - 2 * zeta(5, 3, 3) + 299 * zeta(11) / 2
```

```python
from_f_alphabet(-5 * function('fWord', 2)(5, 3))
```
```text
= zeta(5, 3)
```

## Related functions

[`mzv_motivic.zeta_f_alphabet`](mzv_motivic.zeta_f_alphabet.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

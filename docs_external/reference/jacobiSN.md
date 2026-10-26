# jacobiSN

> `jacobiSN(u, m)`  
> the Jacobi elliptic function sn(u|m).
>
> `jacobiCN(u, m)`  
> cn(u|m).
>
> `jacobiDN(u, m)`  
> dn(u|m).
>
> `jacobiAmplitude(u, m)`  
> am(u|m), the inverse of ellipticF in φ.

*Module:* `wolfsymb`

## Details

- Mathematica: `JacobiSN[u, m]` etc. Values from Arb's theta functions with τ = iK(1 − m)/K(m); real for real arguments.
- am(u|m) is continuous along real u for real m < 1, else the principal arg of cn + i sn.
- Derivatives in u and m (the m-derivatives through E(am(u|m)|m)).

## Examples

### Basic examples

```python
evaluate(jacobiSN(Fraction(2, 3), Fraction(1, 3)), backend='arb', digits=20)
```
```text
= 0.60652362562421679095
```

```python
diff(jacobiSN(u, m), u)
```
```text
= jacobiCN(u, m) * jacobiDN(u, m)
```

### Properties and relations

```python
diff(jacobiAmplitude(u, m), u)
```
```text
= jacobiDN(u, m)
```

```python
evaluate(jacobiSN(Fraction(1, 3), Fraction(1, 2))**2 + jacobiCN(Fraction(1, 3), Fraction(1, 2))**2, backend='arb', digits=15)
```
```text
= 1.00000000000000
```

### Scripts

```ws
N(jacobiSN(1/2, 1/2), 10)
N(jacobiCN(1/2, 1/2), 10)
N(jacobiDN(1/2, 1/2), 10)
N(jacobiAmplitude(1/2, 1/2), 10)
```
```text
0.4707504737
0.8822663949
0.9429724258
0.4901412054
```

## Related functions

[`ellipticF`](ellipticF.md) · [`weierstrassP`](weierstrassP.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

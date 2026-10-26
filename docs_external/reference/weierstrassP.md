# weierstrassP

> `weierstrassP(u, g2, g3)`  
> Weierstrass's ℘(u; g2, g3).
>
> `weierstrassPPrime(u, g2, g3)`  
> ℘'(u), with ℘'² = 4℘³ − g2 ℘ − g3.
>
> `weierstrassZeta(u, g2, g3)`  
> ζ(u), ζ' = −℘.
>
> `weierstrassSigma(u, g2, g3)`  
> σ(u), σ'/σ = ζ.

*Module:* `wolfsymb`

## Details

- Mathematica: `WeierstrassP[u, {g2, g3}]` (read and written in that form).
- The period lattice comes from Carlson half-periods and is accepted only when Arb's invariants of the lattice give back g2, g3; degenerate invariants (g2³ = 27 g3²) raise.
- Derivatives in u in closed form; in g2, g3 derivative heads.

## Examples

### Basic examples

```python
evaluate(weierstrassP(Fraction(1, 2), 2, 3), backend='arb', digits=20)
```
```text
= 4.0317608564258814768
```

```python
diff(weierstrassZeta(u, a, b), u)
```
```text
= -weierstrassP(u, a, b)
```

```python
to_mathematica(weierstrassP(u, a, b))
```
```text
= WeierstrassP[u, {a, b}]
```

### Scripts

```ws
N(weierstrassP(1/2, 2, 3), 10)
N(weierstrassPPrime(1/2, 2, 3), 10)
N(weierstrassZeta(1/2, 2, 3), 10)
N(weierstrassSigma(1/2, 2, 3), 10)
```
```text
4.031760856
-15.84560226
1.995159294
0.4997116317
```

## Related functions

[`jacobiSN`](jacobiSN.md) · [`carlsonRF`](carlsonRF.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

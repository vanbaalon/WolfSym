# ibp.Family.reduce

> `family.reduce(targets)`  
> the reduction of each target index tuple to master integrals, exact in d.
>
> `family.reduce(targets, d=symbol('D'), max_dots=r, max_numerator=s, threads=n)`  
> another symbol for the dimension, the seed limits, the parallel samples.
>
> `family.reduce(targets, symmetries=k)`  
> sector symmetries: 0 none, 1 numerator-free integrals only, 2 (default) also integrals with numerators.

*Module:* `wolfsymb.ibp`

## Details

- Laporta's algorithm: IBP identities on seeds in every non-zero subsector of the targets (extra powers ≤ max_dots, numerator powers ≤ max_numerator, by default those of the targets), integrals ordered by lines, sector, dots and numerators, elimination from the most complex integral down.
- Over finite fields: a numeric probe selects the independent equations; samples in d over several 62-bit primes; Thiele interpolation in d, Chinese remaindering and rational reconstruction, confirmed on an extra prime.
- Zero (scaleless) sectors by the Lee–Pomeransky criterion; sectors whose Symanzik polynomials agree up to relabelling are identified (Pak's algorithm).
- With numerators, the loop-momentum map k → A k + B p (det A = ±1) realising the relabelling on the lines of the sector is solved for by matching line momenta up to sign, as in LiteRed and Kira. The remaining propagators and ISPs are rewritten in the target sector. Relations whose coefficients would be non-linear in symbolic kinematics are skipped.
- Masters are reported as far as the targets need them. The result has `masters`, `rule(t)`, `rules()`, `zero_sectors` and `stats`.

## Examples

### Basic examples

```python
r = bubble.reduce([(1, 2), (2, 2)])
(r.masters, r.rules())
```
```text
= ([(1, 1)], {(1, 2): {(1, 1): -(d - 3) / 3}, (2, 2): {(1, 1): (d - 6) * (d - 3) / 9}})
```

### Scope

```python
t = Family([k], [], [k**2 - 2])
t.reduce([(2,), (3,)]).rules()
```
```text
= {(2,): {(1,): (d - 2) / 4}, (3,): {(1,): (d - 4) * (d - 2) / 32}}
```

```python
k1, k2 = symbols('k1 k2')
sun = Family([k1, k2], [p], [k1**2 - 1, k2**2 - 1, (k1 + k2 + p)**2 - 1, (k1 + p)**2, (k2 + p)**2], {(p, p): 3})
sun.reduce([(2, 1, 1, 0, 0)]).masters
```
```text
= [(1, 1, 2, 0, 0)]
```

### Options

```python
from wolfsymb import symbol
bubble.reduce([(1, 2)], d=symbol('D'), max_dots=2, max_numerator=1, threads=2).rules()
```
```text
= {(1, 2): {(1, 1): -(D - 3) / 3}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `d` |  | `None` |  |
| `max_dots` | int | `-1` |  |
| `max_numerator` | int | `-1` |  |
| `threads` | int | `0` |  |
| `symmetries` | int | `2` |  |

## Algorithms and credits

- Integration by parts: K. G. Chetyrkin, F. V. Tkachov, *Integration by parts: the algorithm to calculate
  β-functions in 4 loops*, Nucl. Phys. B 192 (1981) 159; F. V. Tkachov, Phys. Lett. B 100 (1981) 65.
- Laporta's algorithm: S. Laporta, *High-precision calculation of multiloop Feynman integrals by difference
  equations*, Int. J. Mod. Phys. A 15 (2000) 5087, [hep-ph/0102033](https://arxiv.org/abs/hep-ph/0102033).
- Finite fields and functional reconstruction: A. von Manteuffel, R. M. Schabinger,
  [arXiv:1406.4513](https://arxiv.org/abs/1406.4513); T. Peraro, [arXiv:1608.01902](https://arxiv.org/abs/1608.01902)
  and *FiniteFlow*, [arXiv:1905.08019](https://arxiv.org/abs/1905.08019); J. Klappert, F. Lange, *FireFly*,
  [arXiv:1904.00009](https://arxiv.org/abs/1904.00009), [arXiv:2004.01463](https://arxiv.org/abs/2004.01463).
- Equation selection by a numeric probe, as in *Kira*: P. Maierhöfer, J. Usovitsch, P. Uwer,
  [arXiv:1705.05610](https://arxiv.org/abs/1705.05610); J. Klappert, F. Lange, P. Maierhöfer, J. Usovitsch,
  [arXiv:2008.06494](https://arxiv.org/abs/2008.06494); F. Lange, J. Usovitsch, Z. Wu (Kira 3),
  [arXiv:2505.20197](https://arxiv.org/abs/2505.20197).
- Zero sectors: R. N. Lee, A. A. Pomeransky, *Critical points and number of master integrals*,
  [arXiv:1308.6676](https://arxiv.org/abs/1308.6676); R. N. Lee, *LiteRed*, [arXiv:1212.2685](https://arxiv.org/abs/1212.2685),
  [arXiv:1310.1145](https://arxiv.org/abs/1310.1145).
- Sector symmetries from the Symanzik polynomials: A. Pak, [arXiv:1111.0868](https://arxiv.org/abs/1111.0868); loop-momentum
  maps for integrals with numerators as in *LiteRed* (Lee, arXiv:1212.2685) and *Kira* (Maierhöfer, Usovitsch, Uwer,
  [arXiv:1705.05610](https://arxiv.org/abs/1705.05610)).
- Related public reducers: FIRE (A. V. Smirnov, F. S. Chuharev, M. Zeng, [arXiv:1901.07808](https://arxiv.org/abs/1901.07808),
  [arXiv:2311.02370](https://arxiv.org/abs/2311.02370)), Reduze 2 (A. von Manteuffel, C. Studerus,
  [arXiv:1201.4330](https://arxiv.org/abs/1201.4330)), NeatIBP ([arXiv:2305.08783](https://arxiv.org/abs/2305.08783)),
  Blade ([arXiv:2405.14621](https://arxiv.org/abs/2405.14621)).

## Related functions

[`ibp.Family`](ibp.Family.md) · [`ibp.Family.sector_is_zero`](ibp.Family.sector_is_zero.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

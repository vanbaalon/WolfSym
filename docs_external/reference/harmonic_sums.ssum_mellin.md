# harmonic_sums.ssum_mellin

> `ssum_mellin(indices, x)`  
> (P, M), in harmonic polylogarithms of x, with S(n) = ∫₀¹ (xⁿ − 1)/(x − 1) P(x) dx + ∫₀¹ ((−x)ⁿ − 1)/(x + 1) M(x) dx.

*Module:* `wolfsymb.harmonic_sums`

## Details

- ssum_stuffle(expr): products of sums with the same argument as linear combinations; zsum_to_ssum(expr): zSum (strict inequalities) in sSum.

## Examples

### Basic examples

```python
ssum_mellin([2, 1], 'x')
```
```text
= (pi^2 / 6 - hpl(x, 0, 1), 0)
```

```python
ssum_mellin([-2, 1], 'x')
```
```text
= (0, pi^2 / 6 - hpl(x, 0, 1))
```

```python
ssum_stuffle('sSum(n, 1)*sSum(n, -2)')
```
```text
= sSum(n, -2, 1) - sSum(n, -3) + sSum(n, 1, -2)
```

```python
zsum_to_ssum('zSum(n, 2, 1)')
```
```text
= sSum(n, 2, 1) - sSum(n, 3)
```

## Algorithms and credits

- Mellin representation of S(n) in harmonic polylogarithms (at most k terms for k indices); its Taylor
  expansion at n = 0 in values at 1, the recurrence in n for the other integers, the expansion of the integrand at
  x = 1 for n → ∞: J. A. M. Vermaseren, [hep-ph/9806280](https://arxiv.org/abs/hep-ph/9806280); E. Remiddi,
  J. A. M. Vermaseren, [hep-ph/9905237](https://arxiv.org/abs/hep-ph/9905237); J. Blümlein,
  [arXiv:0901.3106](https://arxiv.org/abs/0901.3106).
- Continuations from even and odd arguments: A. V. Kotikov, V. N. Velizhanin,
  [hep-ph/0501274](https://arxiv.org/abs/hep-ph/0501274).

## Related functions

[`harmonic_sums.ssum_series`](harmonic_sums.ssum_series.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

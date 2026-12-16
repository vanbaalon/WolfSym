# harmonic_sums.ssum_series

> `ssum_series(expr, n, point=0, order=3, parity='even')`  
> the expansion of an expression in nested harmonic sums sSum(n, a1, …, ak) = Σ_{n ≥ i1 ≥ … ≥ ik ≥ 1} Π sign(a_j)^(i_j)/i_j^|a_j| (and zSum, and other functions of n) at any integer, or at 'oo'.

*Module:* `wolfsymb.harmonic_sums`

## Details

- At n = −1, −2, … the sums have poles of order up to their weight. The coefficients are multiple zeta values and Euler sums, reduced to a basis (above weight 8, for Euler sums, they are left as zeta(s1, …)); at infinity they multiply powers of 1/n and log n.
- A sum with negative indices has different analytic continuations from even and odd n: sSumEven(n, …) and sSumOdd(n, …). ssum_series uses the one chosen by parity, the parity of n; for sSum(k n + m, …) the parity of the argument follows. ssum_continue(expr, n, parity) makes the replacement alone.
- The heads also work in series, limit, diff (the derivative is written in nested sums again) and evaluate at complex n. Away from the integers the numerical error is estimated from the last terms of the asymptotic expansion, not proved (Ball.certified is False). ssum(n, a1, …, parity=None) builds a call.

## Examples

### Basic examples

```python
ssum_series('sSum(n, 2, 1)', 'n', -1, 1)
```
```text
= -pi^2 / (6 * (n + 1)) + zeta(3) + pi^4 * (n + 1) / 120 + O((n + 1)^2)
```

```python
ssum_series('sSum(n, 2, 1)', 'n', 'oo', 2)
```
```text
= 2 * zeta(3) + (-EulerGamma - log(n) - 1) / n + (EulerGamma / 2 + log(n) / 2 - 1/4) / n^2 + O(1 / n^3)
```

```python
ssum_series('gamma(n)*sSum(n - 1, 2)', 'n', 0, 0)
```
```text
= -1 / n^3 + EulerGamma / n^2 + (-pi^2 / 12 - EulerGamma^2 / 2) / n + (pi^2 * EulerGamma / 12 + EulerGamma^3 / 6 + 7 * zeta(3) / 3) + O(n)
```

```python
diff(parse('sSum(n, 2, 1)'), parse('n'))
```
```text
= 7 * pi^4 / 360 + pi^2 * sSum(n, 2) / 6 - sSum(n, 2, 2) - 2 * sSum(n, 3, 1)
```

```python
evaluate(parse('sSum(1/3 + 2*I, 2, 1)'), backend='arb', digits=20)
```
```text
= 1.5103395688406690545 + 0.82726005298826652077*I
```

### Options

```python
ssum_series('sSum(n, -2)', 'n', -1, order=1, parity='even')
```
```text
= 1 / (n + 1)^2 - pi^2 / 6 + 3 * zeta(3) * (n + 1) / 2 + O((n + 1)^2)
```

```python
ssum_series('sSum(n, -2)', 'n', point=-1, order=1, parity='odd')
```
```text
= -1 / (n + 1)^2 - 3 * zeta(3) * (n + 1) / 2 + O((n + 1)^2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `point` |  | `0` | the expansion point |
| `order` | int | `3` | The expansion of expr (nested sums and any other functions of n) at an integer point, or at "oo", through ``order``. |
| `parity` | str | `'even'` |  |

## Algorithms and credits

- Mellin representation of S(n) in harmonic polylogarithms (at most k terms for k indices); its Taylor
  expansion at n = 0 in values at 1, the recurrence in n for the other integers, the expansion of the integrand at
  x = 1 for n → ∞: J. A. M. Vermaseren, [hep-ph/9806280](https://arxiv.org/abs/hep-ph/9806280); E. Remiddi,
  J. A. M. Vermaseren, [hep-ph/9905237](https://arxiv.org/abs/hep-ph/9905237); J. Blümlein,
  [arXiv:0901.3106](https://arxiv.org/abs/0901.3106).
- Continuations from even and odd arguments: A. V. Kotikov, V. N. Velizhanin,
  [hep-ph/0501274](https://arxiv.org/abs/hep-ph/0501274).

## Related functions

[`harmonic_sums.ssum_mellin`](harmonic_sums.ssum_mellin.md) · [`hpl_algebra.sv_diagonal`](hpl_algebra.sv_diagonal.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

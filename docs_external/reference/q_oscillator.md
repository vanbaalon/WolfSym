# q_oscillator

> `q_oscillator(q="q", names=("ad", "a"))`  
> the q-deformed oscillator a·ad − q·ad·a = 1.

*Module:* `wolfsymb`

## Details

- This is the Arik–Coon form; q = 1 gives the Weyl algebra.

## Definition

$a a^\dagger - q\,a^\dagger a = 1$.

## Examples

### Basic examples

```python
O = q_oscillator()
O.a * O.ad
```
```text
= q*ad**a + 1
```

```python
O.a * O.ad**2
```
```text
= q^2*ad^2**a + (q + 1)*ad
```

### Options

```python
Qc = q_oscillator(names=('c', 'd'))
Qc.d * Qc.c
```
```text
= q*c**d + 1
```

### Properties and relations

```python
(lambda O: O.a * O.ad**2)(q_oscillator(q=1))
```
```text
= ad^2**a + 2*ad
```

```python
(lambda W: W.a * W.ad**2)(weyl_algebra())
```
```text
= ad^2**a + 2*ad
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `q` |  | `'q'` | The deformation parameter in a*ad = q*ad*a + 1, a string or expression (default the symbol 'q'). |
| `names` |  | `"('ad', 'a')"` | Pair of generator names (creation, annihilation) used for the two generators (default ('ad', 'a')). |

## Algorithms and credits

M. Arik, D. D. Coon, *Hilbert spaces of analytic functions and generalized coherent states*, J. Math. Phys. 17 (1976) 524.

## Related functions

[`weyl_algebra`](weyl_algebra.md) · [`q_commuting_algebra`](q_commuting_algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)

# EtaAlgebra.check_numeric

> `E.check_numeric(lhs, rhs=0, points=3, digits=30)`  
> the largest relative difference of lhs and rhs at random complex points (ball arithmetic).

*Module:* `wolfsymb`

## Details

- Numerical evidence, not a proof: deeper η-words are evaluated from asymptotic series with an estimated tail.

## Examples

### Basic examples

```python
E.check_numeric(eta(u, 2) * eta(u, 3), E.canonical(eta(u, 2) * eta(u, 3)))
```
```text
= 0.0
```

### Options

```python
F = EtaAlgebra(u)
F.check_numeric(eta(u, 2), eta(u, 2) + 1, points=2, digits=20, seed=7)
```
```text
= 1.0
```

```python
F.check_numeric(eta(u, 2) * eta(u, 3) - F.canonical(eta(u, 2) * eta(u, 3)), rhs=0, points=2)
```
```text
= 0.0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `rhs` |  | `0` | Right-hand side compared with lhs (expression or number, default 0); the check measures \|lhs - rhs\| relative to max(1, \|lhs\|). |
| `points` | int | `3` | Number of random complex test points u at which lhs - rhs is evaluated in ball arithmetic (default 3); the largest relative deviation over the points is returned. |
| `digits` | int | `30` | correct significant digits of numerical results |
| `seed` | int | `1` | Integer seed of the pseudo-random generator that picks the test points (default 1), so repeated calls test the same points. |

## Related functions

[`evaluate`](evaluate.md) · [`EtaAlgebra.canonical`](EtaAlgebra.canonical.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)

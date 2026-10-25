# q_commuting_algebra

> `q_commuting_algebra(names, q="q")`  
> generators with x_i x_j = q x_j x_i for i < j (the quantum plane for two generators).

*Module:* `wolfsymb`

## Details

- Normal order keeps the declared order, so x_j x_i (i < j) rewrites to q⁻¹ x_i x_j.

## Definition

$x_i x_j = q\,x_j x_i$ for $i < j$.

## Examples

### Basic examples

```python
P = q_commuting_algebra('x y')
P.y * P.x
```
```text
= (1 / q)*x**y
```

```python
(P.x + P.y)**2
```
```text
= y^2 + ((q + 1) / q)*x**y + x^2
```

### Options

```python
(lambda A: A.y * A.x)(q_commuting_algebra('x y', q=-1))
```
```text
= -x**y
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `q` |  | `'q'` | The commutation parameter in x_i*x_j = q*x_j*x_i for i < j, a string or expression (default the symbol 'q'). |

## Related functions

[`q_oscillator`](q_oscillator.md) · [`grassmann_algebra`](grassmann_algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)

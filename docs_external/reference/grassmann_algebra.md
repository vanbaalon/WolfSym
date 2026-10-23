# grassmann_algebra

> `grassmann_algebra(names)`  
> the exterior (Grassmann) algebra on anticommuting generators: θ_i θ_j = −θ_j θ_i, θ_i² = 0.

*Module:* `wolfsymb`

## Details

- `names` is a list or a space-separated string.

## Examples

### Basic examples

```python
Gr = grassmann_algebra('t1 t2 t3')
Gr.t2 * Gr.t1
```
```text
= -t1**t2
```

```python
Gr.t1 * Gr.t1
```
```text
= 0
```

```python
Gr.t3 * Gr.t2 * Gr.t1
```
```text
= -t1**t2**t3
```

### Properties and relations

```python
(Gr.t1 + Gr.t2)**2
```
```text
= 0
```

The Clifford algebra of the zero metric is the Grassmann algebra:


```python
(lambda C: C.g1 * C.g0 + C.g0 * C.g1)(clifford_algebra([[0, 0], [0, 0]]))
```
```text
= 0
```

## Related functions

[`clifford_algebra`](clifford_algebra.md) · [`anticommutator`](anticommutator.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)

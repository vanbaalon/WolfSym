# anticommutator

> `anticommutator(a, b)`  
> the anticommutator a·b + b·a of two algebra elements, in normal form.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
anticommutator(a, ad)
```
```text
= 2*ad**a + 1
```

```python
Cl = clifford_algebra([[1, 0], [0, -1]])
anticommutator(Cl.g0, Cl.g1)
```
```text
= 0
```

```python
anticommutator(Cl.g1, Cl.g1)
```
```text
= -2
```

## Related functions

[`commutator`](commutator.md) · [`clifford_algebra`](clifford_algebra.md) · [`grassmann_algebra`](grassmann_algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)

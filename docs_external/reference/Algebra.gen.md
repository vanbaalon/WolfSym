# Algebra.gen

> `A.gen(name)`  
> the generator called name.
>
> `A.gen(name, l1, l2, ...)`  
> the member of an indexed family with integer labels l1, l2, ….

*Module:* `wolfsymb`

## Details

- `A.gen("L", -2)` is the same as `A.L(-2)`; members are created on first use.

## Examples

### Basic examples

```python
V = virasoro_algebra()
V.gen('L', -2)
```
```text
= L(-2)
```

```python
V.gen('L', 2) * V.gen('L', -2)
```
```text
= L(-2)**L(2) + 4*L(0) + c / 2
```

```python
Wm = weyl_algebra(modes=True)
Wm.gen('a', 1) * Wm.gen('ad', 1)
```
```text
= ad(1)**a(1) + 1
```

## Related functions

[`algebra`](algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)

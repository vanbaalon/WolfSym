# commutator

> `commutator(a, b)`  
> the commutator a·b − b·a of two algebra elements, in normal form.
>
> `a.commutator(b)`  
> the same, as a method.

*Module:* `wolfsymb`

## Details

- Mathematica (with NCAlgebra or `NonCommutativeMultiply`): `a ** b - b ** a`.

## Examples

### Basic examples

```python
commutator(a, ad)
```
```text
= 1
```

```python
commutator(a, ad**3)
```
```text
= 3*ad^2
```

```python
a.commutator(ad**2 * a)
```
```text
= 2*ad**a
```

### Scope

```python
V = virasoro_algebra()
commutator(V.L(3), V.L(-3))
```
```text
= 6*L(0) + 2 * c
```

```python
D = differential_algebra('x')
commutator(D.D, symbol('x') * D.D)
```
```text
= D
```

### Applications

The sl(2) Casimir is central:


```python
s = lie_algebra(['e', 'f', 'h'], {('e', 'f'): 'h', ('h', 'e'): '2*e', ('h', 'f'): '-2*f'})
Cas = s.e*s.f + s.f*s.e + s.h*s.h/2
[commutator(Cas, X) for X in (s.e, s.f, s.h)]
```
```text
= [0, 0, 0]
```

### Properties and relations

Jacobi identity:


```python
commutator(a, commutator(ad, a*ad)) + commutator(ad, commutator(a*ad, a)) + commutator(a*ad, commutator(a, ad))
```
```text
= 0
```

## Related functions

[`anticommutator`](anticommutator.md) · [`NCElement`](NCElement.md) · [`lie_algebra`](lie_algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)

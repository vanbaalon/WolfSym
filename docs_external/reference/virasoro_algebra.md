# virasoro_algebra

> `virasoro_algebra(c="c", name="L")`  
> the Virasoro algebra [L(m), L(n)] = (m − n) L(m + n) + c/12 (m³ − m) δ_{m+n,0}.

*Module:* `wolfsymb`

## Details

- L is an indexed family with one integer label; the commutator is an exchange template instantiated on first use and cached per pair. Normal order: increasing labels.
- `check_confluence` checks the Jacobi identity on the label window [−label_range, label_range].

## Definition

$[L_m, L_n] = (m-n)\,L_{m+n} + \frac{c}{12}\,(m^3 - m)\,\delta_{m+n,0}$.

## Examples

### Basic examples

```python
V = virasoro_algebra()
V.L(2) * V.L(-2)
```
```text
= L(-2)**L(2) + 4*L(0) + c / 2
```

```python
commutator(V.L(3), V.L(-3))
```
```text
= 6*L(0) + 2 * c
```

```python
V.L(-1) * V.L(1)
```
```text
= L(-1)**L(1)
```

### Options

```python
(lambda V: V.L(2) * V.L(-2))(virasoro_algebra(c=Fraction(1, 2)))
```
```text
= L(-2)**L(2) + 4*L(0) + 1/4
```

```python
virasoro_algebra(c='c', name='M')
```
```text
= Algebra(M(1 labels))
```

### Applications

Norm of the level-2 state L(-2)|0>: <0|L(2) L(-2)|0> = c/2 (drop terms with L(n>=0) on the right)


```python
(V.L(2) * V.L(-2)).terms()
```
```text
= [([L(-2), L(2)], 1), ([L(0)], 4), ([], c / 2)]
```

### Properties and relations

```python
V.check_confluence()['confluent']
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `c` |  | `'c'` | Central charge in the term c/12*(m^3 - m)*delta(m + n), a string or expression (default the symbol 'c'). |
| `name` | str | `'L'` | the display name of the result |

## Algorithms and credits

M. A. Virasoro, *Subsidiary conditions and ghosts in dual-resonance models*, Phys. Rev. D 1 (1970) 2933, [doi:10.1103/PhysRevD.1.2933](https://doi.org/10.1103/PhysRevD.1.2933).

## Related functions

[`lie_algebra`](lie_algebra.md) · [`algebra`](algebra.md) · [`commutator`](commutator.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)

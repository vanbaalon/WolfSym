# hermite_normal_form

> `hermite_normal_form(A)`  
> the Hermite normal form of an integer matrix, without the transformation.
>
> `hermite_normal_form(A, modulus=D)`  
> FLINT's modular algorithm, for a known multiple D of the lattice determinant.

*Module:* `wolfsymb`

## Details

- The H of hermite_decomposition (FLINT, Pernet-Stein), about twice as fast because U is not formed: 0.1 s for a 390 x 80 matrix.
- modulus=D (Domich-Kannan-Trotter) needs full column rank and at least as many rows as columns. D is the caller's guarantee: with a wrong D the result is the Hermite form of the larger lattice L + D Z^n; only a pivot product not dividing D is detected.
- Equal Hermite forms mean equal lattices: the standard test of lattice equality.

## Examples

### Basic examples

```python
hermite_normal_form([[2, 4], [1, 2]])
```
```text
= [[1, 2], [0, 0]]
```

```python
hermite_normal_form([[2, 4, 4], [-6, 6, 12], [10, -4, -16]], modulus=144)
```
```text
= [[2, 4, 4], [0, 6, 0], [0, 0, 12]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` |  | `None` | modulus=D, a positive multiple of the lattice determinant (full column rank, at least as many rows as columns), uses FLINT's modular algorithm (Domich-Kannan-Trotter). |

## Related functions

[`hermite_decomposition`](hermite_decomposition.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)

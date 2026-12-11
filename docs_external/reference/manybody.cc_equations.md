# manybody.cc_equations

> `cc_equations(level='CCSD', occupied='ijklmn', virtual='abcdeg', max_power=4)`  
> the coupled-cluster energy and residuals: a dict 'energy', 't1' (CCSD only), 't2' of WickResult.

*Module:* `wolfsymb.manybody`

## Details

- A WickResult has `terms` (coefficient, ((tensor, (indices...)), ...)), `expr` (the sum as an expression of f, v, t1, t2), `contractions` (full contractions before merging) and `len`.
- `level` is 'CCSD' or 'CCD'. The first two occupied and virtual names are the externals (i, j, a, b); the rest name the summed indices. `max_power` truncates the commutator series (4 is exact for a two-body Hamiltonian).
- Conventions: f(p, q) = f(q, p); v(p, q, r, s) = <pq||rs>, antisymmetric in (p, q) and (r, s), v(p, q, r, s) = v(r, s, p, q); t2 antisymmetric in (a, b) and in (i, j).

## Examples

### Basic examples

```python
eq['energy'].expr
```
```text
= t1(a, i) * t1(b, j) * v(i, j, a, b) / 2 + f(i, a) * t1(a, i) + t2(a, b, i, j) * v(i, j, a, b) / 4
```

```python
[len(eq[k]) for k in ('energy', 't1', 't2')]
```
```text
= [3, 14, 63]
```

### Scope

```python
cc_equations('CCD')['t2'].terms[:3]
```
```text
= [(Fraction(1, 1), (('f', ('i', 'k')), ('t2', ('a', 'b', 'j', 'k')))), (Fraction(-1, 1), (('f', ('j', 'k')), ('t2', ('a', 'b', 'i', 'k')))), (Fraction(-1, 1), (('f', ('a', 'c')), ('t2', ('b', 'c', 'i', 'j'))))]
```

```python
len(cc_equations('CCSD', max_power=2)['t2'])
```
```text
= 48
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `level` |  | `'CCSD'` | ``level`` is "CCSD" or "CCD". |
| `occupied` |  | `'ijklmn'` | ``occupied`` and ``virtual`` are the index names, externals first (i, j and a, b), then the names given to summed indices. |
| `virtual` |  | `'abcdeg'` | ``occupied`` and ``virtual`` are the index names, externals first (i, j and a, b), then the names given to summed indices. |
| `max_power` |  | `4` | ``max_power`` truncates the commutator series (4 is exact for a two-body Hamiltonian). |

## Errors

- `E_UNSUPPORTED_DOMAIN`: an unknown level, or too few index names

## Related functions

[`manybody.cc_canonicalize`](manybody.cc_canonicalize.md) · [`manybody.cc_evaluate`](manybody.cc_evaluate.md) · [`ccEquations`](ccEquations.md)

## Guides

[Coupled-cluster equations (Wick's theorem)](guide-manybody.md)

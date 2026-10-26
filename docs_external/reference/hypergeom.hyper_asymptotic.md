# hypergeom.hyper_asymptotic

> `hypergeom.hyper_asymptotic(F, z, limit='infinity', direction=0, terms=8)`  
> the expansion of F as z → limit along ph z = direction: formal series, leading term, sector, connection constants, Stokes lines and a remainder bound (certified or heuristic).

*Module:* `wolfsymb.hypergeom`

## Details

- q+1Fq at ∞ and at 1: convergent Frobenius expansions (logarithms when resonant) with certified constants and remainders; symbolic parameters for 2F1 off resonance.
- Kummer U and M: DLMF 13.7 with sectors and Stokes lines; the U remainder is certified for |ph z| ≤ π/2, |z| ≥ 2|b − 2a|, otherwise heuristic. `require_remainder_bound=True` refuses heuristic bounds.
- `evaluate(z)` returns (value, bound) for numeric parameters.

## Examples

### Basic examples

```python
a, b = symbols('a b')
A = hyper_asymptotic(hypergeometricU(a, b, z), z, 'infinity', direction=0, terms=3)
A.leading
```
```text
= z^(-a)
```

```python
A.formal_series
```
```text
= z^(-a) * ((a^2 - 2 * a * b + b^2 + 3 * a - 3 * b + 2) * (a^2 + a) / (2 * z^2) - a * (a - b + 1) / z + 1)
```

```python
A.sector
```
```text
= Sector(-1.5 pi < ph z < +1.5 pi: |ph z| <= 3 pi/2 - delta (DLMF 13.7.3); |ph z| > pi is on sheets continued across the cut (-oo, 0])
```

### Scope

```python
A = hyper_asymptotic(hypergeometric2F1(rational(1, 3), rational(4, 3), rational(5, 2), z), z, 'infinity', terms=4)
A.formal_series
```
```text
= C1 * (7 * log(-z) / (18 * z) - 7 * log(-z) / (162 * z^2) - 7 / (24 * z^2) - 245 * log(-z) / (17496 * z^3) - 17507 / (209952 * z^3) + 1) / (-z)^(1/3) + C2 * (1 / (9 * z^2) - 1 / z + 35 / (972 * z^3)) / (-z)^(1/3)
```

```python
A.evaluate(-20, 20)
```
```text
= (mpc(real='0.47359482657110654', imag='0.0'), 2.0957652624689165e-07)
```

```python
# near z = 1 (resonant c - a - b = 0: log(1 - z))
hyper_asymptotic(hypergeometric2F1(rational(1, 3), rational(2, 3), 1, z), variable=z, limit=1, terms=2, digits=20, parameters='fixed', branch='principal').formal_series
```
```text
= C1 * (11/9 - 2 * z / 9) + C2 * (2 * log(1 - z) * (1 - z) / 9 - 5 * z / 9 + log(1 - z) + 5/9)
```

```python
hyper_asymptotic(hypergeometric1F1(rational(1, 3), rational(5, 2), z), z, direction=0.3, terms=3).stokes_lines
```
```text
= [0.0, -3.141592653589793, 3.141592653589793]
```

### Possible issues

```python
U = hypergeometricU(rational(1, 3), rational(5, 2), z)
try:
    hyper_asymptotic(U, z, direction=3.0, require_remainder_bound=True)
except Exception as e:
    print(type(e).__name__)
```
```text
NoCertifiedMethod
```

### Scripts

```ws
hyperAsymptotic(hypergeometricU(a, b, x), x, "infinity", 3)
```
```text
x^(-a) * ((a^2 - 2 * a * b + b^2 + 3 * a - 3 * b + 2) * (a^2 + a) / (2 * x^2) - a * (a - b + 1) / x + 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` |  | `None` | Returns an AsymptoticExpansion: ``formal_series`` (an Expr in ``variable``), ``leading``, ``sector``, ``connection_constants`` (exact where known, else certified balls), ``remainder_bound`` (kind "certified" or "heuristic"), ``stokes_lines``/``anti_stokes_lines`` (Kummer), ``validity``, ``evaluate(z)``. ``require_remainder_bound=True`` raises NoCertifiedMethod when no proved bound applies. |
| `limit` |  | `'infinity'` | The expansion of a hypergeometric function as its argument tends to ``limit`` ("infinity"/oo, or 1 for q+1Fq) along ``direction`` (ph z, radians), with ``terms`` terms per series. Returns an AsymptoticExpansion: ``formal_series`` (an Expr in ``variable``), ``leading``, ``sector``, ``connection_constants`` (exact where known, else certified balls), ``remainder_bound`` (kind "certified" or "heuristic"), ``stokes_lines``/``anti_stokes_lines`` (Kummer), ``validity``, ``evaluate(z)``. ``require_remainder_bound=True`` raises NoCertifiedMethod when no proved bound applies. |
| `direction` |  | `0` | The expansion of a hypergeometric function as its argument tends to ``limit`` ("infinity"/oo, or 1 for q+1Fq) along ``direction`` (ph z, radians), with ``terms`` terms per series. Returns an AsymptoticExpansion: ``formal_series`` (an Expr in ``variable``), ``leading``, ``sector``, ``connection_constants`` (exact where known, else certified balls), ``remainder_bound`` (kind "certified" or "heuristic"), ``stokes_lines``/``anti_stokes_lines`` (Kummer), ``validity``, ``evaluate(z)``. ``require_remainder_bound=True`` raises NoCertifiedMethod when no proved bound applies. |
| `terms` | int | `8` | The expansion of a hypergeometric function as its argument tends to ``limit`` ("infinity"/oo, or 1 for q+1Fq) along ``direction`` (ph z, radians), with ``terms`` terms per series. Returns an AsymptoticExpansion: ``formal_series`` (an Expr in ``variable``), ``leading``, ``sector``, ``connection_constants`` (exact where known, else certified balls), ``remainder_bound`` (kind "certified" or "heuristic"), ``stokes_lines``/``anti_stokes_lines`` (Kummer), ``validity``, ``evaluate(z)``. ``require_remainder_bound=True`` raises NoCertifiedMethod when no proved bound applies. |
| `parameters` | str | `'fixed'` |  |
| `branch` |  | `None` | Only principal branches (branch=None) are implemented; continued sheets go through hyper_continue. |
| `require_remainder_bound` | bool | `False` | Returns an AsymptoticExpansion: ``formal_series`` (an Expr in ``variable``), ``leading``, ``sector``, ``connection_constants`` (exact where known, else certified balls), ``remainder_bound`` (kind "certified" or "heuristic"), ``stokes_lines``/``anti_stokes_lines`` (Kummer), ``validity``, ``evaluate(z)``. ``require_remainder_bound=True`` raises NoCertifiedMethod when no proved bound applies. |
| `digits` | int | `30` | correct significant digits of numerical results |

## Errors

- `E_NO_CERTIFIED_METHOD`: require_remainder_bound=True where only a heuristic bound exists
- `E_BRANCH_REQUIRED`: a non-principal branch (continue the germ instead)

## Algorithms and credits

- q+1Fq at z → ∞ and z → 1: F = Σ C_j y_j in the Frobenius basis at the point, C_j from the certified
  connection matrix (exact Gamma quotients for 2F1 off resonance, DLMF 15.8.2, 15.10.21), exact series
  coefficients from the recurrence, remainder from the kernel's majorant (convergent expansions).
- Kummer U, M: DLMF 13.7.2–13.7.3; the U remainder by DLMF 13.7.5 (F. W. J. Olver, *Asymptotics and Special
  Functions*, 1974, §7.10) applied for |ph z| ≤ π/2 and |z| ≥ 2|b − 2a|; elsewhere the first omitted terms,
  labelled heuristic.

## Related functions

[`hypergeom.hyper_connection_matrix`](hypergeom.hyper_connection_matrix.md) · [`hypergeom.hyper_germ`](hypergeom.hyper_germ.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)

# hypergeom.HolonomicSystem

> `F.system()`  
> the HolonomicSystem of a family: annihilating θ-operator, singular points, local exponents, rank, irregular points and exceptional parameter divisors.

*Module:* `wolfsymb.hypergeom`

## Details

- `operator` (a ThetaOperator), `variable`, `parameters`, `singular_points` (oo for infinity), `exponents[point]` (regular singular points; at infinity the ρ of solutions ~ z^(−ρ)), `irregular`, `rank` (the generic dimension of the solution space), `divisors`.
- A `Divisor` is a parameter locus {expr ∈ condition} where a generic statement can fail: `condition` in zero, integer, nonpositive_integer, positive_integer, nonnegative_integer; `kind` says what fails (lower_pole, reducible, log_resonance_1, shift_step, ...); `note` explains it.

## Examples

### Basic examples

```python
S = F.system()
S.rank, S.singular_points, S.exponents
```
```text
= (2, [0, 1, oo], {0: [0, 1 - c], 1: [0, c - a - b], oo: [a, b]})
```

```python
[str(d) for d in S.divisors][:3]
```
```text
= ['c ∈ ℤ≤0', 'a ∈ ℤ≤0', 'b ∈ ℤ≤0']
```

```python
S.divisors[0].kind
```
```text
= lower_pole
```

## Related functions

[`hypergeom.hyper_family`](hypergeom.hyper_family.md) · [`hypergeom.annihilator`](hypergeom.annihilator.md) · [`hypergeom.hyper_poles`](hypergeom.hyper_poles.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)

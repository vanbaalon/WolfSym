# Solutions

> `S.exact()`  
> the solutions as dicts unknown → value (rational, radical or AlgebraicNumber), grouped by the factors of m.
>
> `S.numeric(digits=30)`  
> certified complex balls for all solutions.
>
> `S.real(digits=30)`  
> the real solutions (certified).
>
> `S.rur`  
> the representation {"T", "t", "m", "mu", "g"}.
>
> `len(S), S.dimension, S.multiplicities()`  
> distinct solutions, solutions with multiplicity, multiplicities in the order of exact().

*Module:* `wolfsymb`

## Details

- Iterating gives `exact()`. A solution with multiplicity e has a t-value that is an e-fold root of mu, the minimal polynomial of t.
- `numeric` and `real` order the solutions by the t-values as roots of m (real ones increasing first).

## Examples

### Basic examples

```python
S = solve([x**3 - x - 1, y - x**2], [x, y])
S.rur
```
```text
= {'T': T, 't': y, 'm': T^3 - 2 * T^2 + T - 1, 'mu': T^3 - 2 * T^2 + T - 1, 'g': {x: 3 * T - 1, y: 2 * T^2 - 2 * T + 3}}
```

```python
[{k: str(v) for k, v in s.items()} for s in S.numeric(15)]
```
```text
= [{x: '1.32471795724475', y: '1.75487766624669'}, {x: '-0.662358978622373 + -0.562279512062301*I', y: '0.122561166876654 + 0.744861766619744*I'}, {x: '-0.662358978622373 + 0.562279512062301*I', y: '0.122561166876654 + -0.744861766619744*I'}]
```

## Related functions

[`solve`](solve.md) · [`AlgebraicNumber`](AlgebraicNumber.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)

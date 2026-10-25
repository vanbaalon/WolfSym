# ParametricSolutions

> `S.exact()`  
> the generic solutions as dicts unknown → value (free unknowns map to themselves).
>
> `S.parameters, S.free`  
> the symbols the solutions depend on, and the free unknowns among them.
>
> `S.conditions`  
> irreducible polynomials in the parameters: where none vanishes, the generic solutions are exactly the solutions.
>
> `S.cases()`  
> [(g, solutions)]: the system solved on each hypersurface g = 0, recursively (each result has its own cases()).
>
> `S.multiplicities()`  
> the generic multiplicity of each solution, in the order of exact().
>
> `S.at(values)`  
> the exact `Solutions` of the system at {parameter: number}.
>
> `len(S), S.dimension`  
> the number of generic solutions, and the dimension of the solution set.

*Module:* `wolfsymb`

## Details

- The conditions are sufficient: the lex leading coefficients of the basis (where they do not vanish, the basis specialises, Kalkbrener), the leading coefficients of the factors of m(T), their discriminants and pairwise resultants (no two solutions merge). Outside their zero set the specialised system has exactly the generic solutions, all distinct. They may include hypersurfaces where only the separating element T degenerates (x² = a, y² = b with T = x + 2y gives a − 4b); `cases()` then finds the same solutions.
- `cases()` adds g = 0 to the system and makes a parameter of g of lowest degree an unknown (a free unknown already is one), so the case results list that parameter too; together with the generic solutions they describe every parameter value, recursively.
- `multiplicities()` solves exactly at a random point of the parameters and matches the solutions to the components through T.
- Iterating gives `exact()`; `components` holds, per irreducible factor f(T), the coefficients of f and each unknown as (h, c) with unknown = h(T)/c.

## Examples

### Basic examples

```python
S = solve([a*x**2 - 1], [x])
S.exact(), S.conditions
```
```text
= ([{x: -1 / sqrt(a)}, {x: 1 / sqrt(a)}], [a])
```

```python
S.at({a: 4}).exact()
```
```text
= [{x: 1/2}, {x: -1/2}]
```

```python
S.cases()
```
```text
= [(a, Solutions(0 distinct, dimension 0))]
```

### Scope

A circle: y is free:


```python
solve([x**2 + y**2 - 1], [x, y]).exact()
```
```text
= [{x: -sqrt(1 - y^2), y: y}, {x: sqrt(1 - y^2), y: y}]
```

### Properties and relations

Tangency of a line and a circle: the case 2a = b^2 has one double point


```python
S = solve([x**2 + y**2 - a, x - y - b], [x, y])
S.conditions
```
```text
= [2 * a - b^2]
```

```python
[(g, R.exact()) for g, R in S.cases()]
```
```text
= [(2 * a - b^2, [{x: b / 2, y: -b / 2, a: b^2 / 2}])]
```

```python
solve([(x - a)**2*(x - 1)], [x]).multiplicities()
```
```text
= [1, 2]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `given` |  | `'()'` | Tuple of the symbols that are parameters of the system rather than unknowns (default empty); solve() sets it, and cases() and at() treat these symbols as the ones to specialise. |
| `form` |  | `None` | Dictionary {unknown: integer weight} of the separating linear form T = sum weight*unknown that was used to bring the system into shape position; filled by solve(), and used when computing multiplicities (None, default, is treated as empty). |

## Related functions

[`solve`](solve.md) · [`AlgebraicFunction`](AlgebraicFunction.md) · [`Solutions`](Solutions.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)

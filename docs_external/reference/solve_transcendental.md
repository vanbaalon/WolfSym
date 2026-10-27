# solve_transcendental

> `solve_transcendental(equation, x, domain='complexes', principal=False)`  
> solutions of one equation in one unknown beyond polynomials.
>
> `solve(equations, unknowns, domain=None, principal=False)`  
> solve dispatches here when an equation is not polynomial in its unknowns, or when domain= is given.

*Module:* `wolfsymb`

## Details

- Methods, per irreducible factor of the numerator: (1) one occurrence of the unknown is isolated by inverting the outermost head (exp, log, sin, cos, tan, cot, sec, csc, sinh, cosh, tanh, their inverses, powers x^a with rational or symbolic a, a^x). Periodic inversions generate integer constants C1, C2, ... (Mathematica C[1]); a solution carrying a constant holds for every integer value of it. Complex exp uses 2 pi i C1. (2) A polynomial in u = f(x), f an exponential or circular/hyperbolic function of one argument, is solved exactly and each root inverted; roots outside the range of f are discarded (for domain='reals': |sin| <= 1, exp > 0, cosh >= 1, ... certified exactly or with Arb). (3) Lambert W: (q0 + q1 x) a^(c x + d) = r, a^(c x + d) = g x + h (a^x = b x, x + e^x = c) and x^x = r give productLog. Over the complexes the branch is a generated integer (all solutions); over the reals only the real branches k = 0 and k = -1 occur. x^x = r over the complexes returns the principal solution and says the list is partial. (4) Radicals are eliminated with a lex Groebner basis; every candidate is verified exactly in the original equation on the principal branch, so spurious roots of squaring are removed.
- Parameters other than the unknown give conditions (a != 0, a > 0) in .conditions[k]; with domain='reals' they are taken as real. Conditions are never dropped. A case that no method covers (sin(x) == x/10) raises E_UNSUPPORTED_DOMAIN instead of returning a partial list.

## Examples

### Basic examples

```python
solve_transcendental('sin(x) == 1/2', 'x')
```
```text
= TranscendentalSolutions(x = 2 * pi * C1 + pi / 6 for C1 in Z; x = 2 * pi * C1 + 5 * pi / 6 for C1 in Z)
```

```python
solve_transcendental('exp(2*x) - 3*exp(x) + 2 == 0', 'x', domain='reals')
```
```text
= TranscendentalSolutions(x = 0; x = log(2))
```

```python
solve_transcendental('x*exp(x) == 1', 'x', domain='reals')
```
```text
= TranscendentalSolutions(x = productLog(1))
```

```python
solve_transcendental('2^x == 3*x', 'x', domain='reals')
```
```text
= TranscendentalSolutions(x = -productLog(-log(2) / 3) / log(2); x = -productLog(-1, -log(2) / 3) / log(2))
```

```python
solve_transcendental('sqrt(x+1) == x-1', 'x')
```
```text
= TranscendentalSolutions(x = 3)
```

assumptions drop the conditions they prove (compare the two):


```python
solve_transcendental('a*exp(x) == 1', 'x')
```
```text
= TranscendentalSolutions(x = 2 * I * pi * C1 + log(1 / a) [0 != a, 0 != 1 / a] for C1 in Z)
```

```python
solve_transcendental('a*exp(x) == 1', 'x', assumptions='a>0')
```
```text
= TranscendentalSolutions(x = 2 * I * pi * C1 + log(1 / a) for C1 in Z)
```

```python
solve_transcendental('exp(x) == -1', 'x', domain='reals')
```
```text
= TranscendentalSolutions(no solutions)
```

```python
solve_transcendental('sin(x) == 1/2', 'x', principal=True)
```
```text
= TranscendentalSolutions(x = pi / 6; x = 5 * pi / 6) (partial: principal=True: periodic constants set to 0 and Lambert branches limited to k = 0; further solutions exist)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `domain` | 'complexes' \| 'reals' \| 'positives' \| 'integers' | `'complexes'` | where solutions are sought; 'integers' only when the solution list is finite or an integer progression, else E_UNSUPPORTED_DOMAIN |
| `principal` | bool | `False` | no generated constants: periodic constants are 0 and Lambert W keeps k = 0. Mathematica's default Solve returns principal solutions with a message; here the default is the general family and principal=True is the subset, flagged complete == False |
| `assumptions` |  | `None` |  |

## Returns

TranscendentalSolutions: a sequence of {x: value} with .conditions, .constants, .complete, .messages, .at(C1=2)

## Errors

- `E_UNSUPPORTED_DOMAIN`: no method applies, a candidate cannot be verified, or the domain is not decided

## Related functions

[`product_log`](product_log.md) · [`solve`](solve.md)

## Guides

[Transcendental and radical equations](guide-transcendental-solve.md)

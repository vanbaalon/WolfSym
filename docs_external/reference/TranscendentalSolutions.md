# TranscendentalSolutions

> `solve_transcendental(equation, x)`  
> returns a TranscendentalSolutions: one {x: value} per solution family.
>
> `S.exact()`  
> the list of {unknown: value} dictionaries; S[k], len(S) and iteration give the same rows.
>
> `S.conditions[k]`  
> predicates under which solution k holds (parameter conditions such as a > 0).
>
> `S.constants[k]`  
> the names of the integer constants (C1, C2, ...) that solution k contains; each is in Z.
>
> `S.at(C1=2)`  
> the rows with the named constants replaced by integers.
>
> `S.numeric(digits=30, C1=2)`  
> a ball for each solution, with the constants given.

*Module:* `wolfsymb.transsolve`

## Details

- `complete` is False when the list may omit solutions (principal=True drops the periodic and Lambert W families); `messages` says what was dropped. `domain` and `principal` record the options used.
- A missing constant in `numeric` or `at` leaves the symbol C1 in the value (`at`) or is an error (`numeric`).

## Examples

### Basic examples

```python
S = solve_transcendental('sin(x) == 1/2', 'x')
S.exact(), S.constants
```
```text
= ([{x: 2 * pi * C1 + pi / 6}, {x: 2 * pi * C1 + 5 * pi / 6}], (('C1',), ('C1',)))
```

```python
S = solve_transcendental('sin(x) == 1/2', 'x')
S.at(C1=1)
```
```text
= [{x: 13 * pi / 6}, {x: 17 * pi / 6}]
```

```python
S = solve_transcendental('a*exp(x) == 1', 'x')
S.conditions
```
```text
= ((0 != a, 0 != 1 / a),)
```

```python
S = solve_transcendental('sin(x) == 1/2', 'x', principal=True)
S.complete, len(S)
```
```text
= (False, 2)
```

### Constructing a result

The solver builds these objects; complete, messages and domain are the fields it fills:


```python
S = TranscendentalSolutions('x', [{'x': parse('log(2)')}], [()], [()], complete=False, messages=['other branches omitted'], domain='reals')
S, S.complete, S.messages, S.domain
```
```text
= (TranscendentalSolutions(x = log(2)) (partial: other branches omitted), False, ('other branches omitted',), 'reals')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `complete` |  | `True` | ``conditions[k]`` are the predicates under which solution k holds (parameter conditions such as ``a > 0``); ``constants[k]`` names the generated integer constants of solution k (each is in Z). ``complete`` is False when the list may omit solutions; ``messages`` explains. |
| `messages` |  | `'()'` | ``conditions[k]`` are the predicates under which solution k holds (parameter conditions such as ``a > 0``); ``constants[k]`` names the generated integer constants of solution k (each is in Z). ``complete`` is False when the list may omit solutions; ``messages`` explains. |
| `domain` |  | `'complexes'` | ``domain`` and ``principal`` are the options used. |
| `principal` |  | `False` | ``domain`` and ``principal`` are the options used. |

## Returns

sequence of {unknown: value}; attributes conditions, constants, complete, messages, domain, principal

## Errors

- `E_UNSUPPORTED_DOMAIN`: no method applies, a candidate cannot be verified, or the domain is not decided

## Related functions

[`solve_transcendental`](solve_transcendental.md) · [`product_log`](product_log.md)

## Guides

[Transcendental and radical equations](guide-transcendental-solve.md)

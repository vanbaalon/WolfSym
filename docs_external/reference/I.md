# I

> `I`  
> the imaginary unit i, an exact number with I**2 = −1.

*Module:* `wolfsymb`

## Details

- `I` is a `number` node (the Gaussian rational 0 + 1i) in the default context; numbers are exact elements of Q(i).
- FacetIR and Mathematica both write `I`; LaTeX prints `\mathrm{i}`. The name is protected.
- To get i in another context, parse it there: `parse("I", context=ctx)`.
- Mathematica: `I`; SymPy: `I`.

## Examples

### Basic examples

```python
I**2
```
```text
= -1
```

```python
(1 + 2*I)*(3 - I)
```
```text
= 5 + 5 * I
```

### Scope

```python
1 / (1 + I)
```
```text
= 1/2 - 1/2 * I
```

```python
sqrt(-4), exp(I*pi), log(-1)
```
```text
= (2 * I, -1, I * pi)
```

```python
expand((x + I)**2)
```
```text
= x^2 + 2 * I * x - 1
```

### Properties and relations

```python
together(1 / (x + I))
```
```text
= (x - I) / (x^2 + 1)
```

```python
I.kind, I.is_number()
```
```text
= ('number', True)
```

### Possible issues

```python
# raises
(1 + I).to_python()
```
```text
! TypeError: not a real number
```

```python
# raises
symbol('x', context=context(a='1')) * I
```
```text
! ContextMismatchError: expressions from different contexts cannot be combined; use wolfsymb.import_
```

```python
parse('I', context=context(a='1')) * symbol('x', context=context(a='1'))
```
```text
= I * x
```

## Related functions

[`number`](number.md) · [`pi`](pi.md) · [`E`](E.md) · [`factor`](factor.md) · [`together`](together.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

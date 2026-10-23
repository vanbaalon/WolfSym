# E

> `E`  
> Euler's number e, represented as the call `exp(1)`.

*Module:* `wolfsymb`

## Details

- `E` is `exp(1)`, so the exp rules apply: `E**x → exp(x)`, `exp(x)*E → exp(x + 1)`.
- It prints as `exp(1)` in FacetIR, `Exp[1]` in Mathematica and `e^{1}` in LaTeX. Reading Mathematica's `E` gives the same node.
- The FacetIR text `E` is an ordinary symbol, not this constant.
- Mathematica: `E`; SymPy: `E`.

## Examples

### Basic examples

```python
E
```
```text
= exp(1)
```

```python
E**x, E*exp(x)
```
```text
= (exp(x), exp(x + 1))
```

### Scope

```python
diff(E**(2*x), x)
```
```text
= 2 * exp(2 * x)
```

```python
evaluate(E, backend='arb', digits=30).real
```
```text
= 2.71828182845904523536028747135
```

### Properties and relations

```python
E == exp(1), from_mathematica('E') == E
```
```text
= (True, True)
```

### Possible issues

The surface text E is a symbol (only exp(1) is the constant):


```python
parse('E') == E, parse('exp(1)') == E
```
```text
= (False, True)
```

log(exp(r)) = r for real rational r:


```python
log(E), log(E**3)
```
```text
= (1, 3)
```

## Related functions

[`pi`](pi.md) · [`EulerGamma`](EulerGamma.md) · [`exp`](exp.md) · [`log`](log.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

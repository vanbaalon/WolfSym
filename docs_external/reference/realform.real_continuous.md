# realform.real_continuous

> `realform.real_continuous(F, f, x)`  
> the antiderivative F of a real integrand f, made real and continuous where f is.

*Module:* `wolfsymb.realform`

## Details

- Logarithms of sign-changing functions are merged over integer combinations and written log(B²)/2 (B² reduced to multiple angles); (1/2) log((1 + sin x)/(1 − sin x)) becomes atanh(sin x).
- Arctangents that jump where t = tan(u) passes through infinity are rewritten by Rioboo's LogToAtan and atan(k tan u) = u + atan(a sin 2u/(1 − a cos 2u)) (Jeffrey and Rich): ∫1/(2 + cos x) is continuous on the whole line.
- The new form is checked (its derivative numerically, exactly when arctangents changed; realness; no jumps on a grid); F itself is returned when nothing changes or the check fails. Logarithms of polynomials keep the usual form (log x for 1/x).

## Examples

### Basic examples

```python
real_continuous(2/sqrt(3)*atan(tan(x/2)/sqrt(3)), 1/(2 + cos(x)), x)
```
```text
= sqrt(3) * (x + 2 * atan(sin(x) * (sqrt(3) - 2) / (1 - cos(x) * (sqrt(3) - 2)))) / 3
```

```python
real_continuous(log(1 + sin(x))/2 - log(1 - sin(x))/2, 1/cos(x), x)
```
```text
= -log((1 - sin(x)) / (sin(x) + 1)) / 2
```

### Properties and relations

```python
integrate(1/(2 + cos(x)), x)
```
```text
= sqrt(3) * (x + 2 * atan(sin(x) * (sqrt(3) - 2) / (1 - cos(x) * (sqrt(3) - 2)))) / 3
```

```python
integrate(sec(x), x)
```
```text
= atanh(sin(x))
```

## Algorithms and credits

- R. Rioboo, "Towards faster real algebraic numbers", J. Symbolic Comput. 36 (2003) 513-533 (LogToAtan).
- D. J. Jeffrey, A. D. Rich, "The evaluation of trigonometric integrals avoiding spurious discontinuities", ACM
  Trans. Math. Software 20 (1994) 124-135.

## Related functions

[`integrate`](integrate.md) · [`sec`](sec.md) · [`root_sum_explicit`](root_sum_explicit.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

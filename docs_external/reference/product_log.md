# product_log

> `product_log(z)`  
> the principal Lambert W function W_0(z).
>
> `product_log(k, z)`  
> the branch k.

*Module:* `wolfsymb`

## Details

- W_k(z) solves w exp(w) = z (Mathematica ProductLog[k, z]); productLog(z) is k = 0. Exact values: W_0(0) = 0, W_0(e) = 1, W_0(-1/e) = W_-1(-1/e) = -1, W_0(-pi/2) = i pi/2, W_0(2 log 2) = log 2. Numeric values are product_log_numeric (the kernel evaluator N does not know the head yet).

## Examples

### Basic examples

```python
product_log(1)
```
```text
= productLog(1)
```

```python
product_log(-1, 2)
```
```text
= productLog(-1, 2)
```

```python
product_log(0, 0)
```
```text
= 0
```

```ws
productLog(1)
```
```text
productLog(1)
```

## Returns

Expr (declared function productLog)

## Errors

- `E_UNSUPPORTED_DOMAIN`: no method applies, a candidate cannot be verified, or the domain is not decided

## Related functions

[`product_log_numeric`](product_log_numeric.md) · [`product_log_derivative`](product_log_derivative.md) · [`solve_transcendental`](solve_transcendental.md)

## Guides

[Transcendental and radical equations](guide-transcendental-solve.md)

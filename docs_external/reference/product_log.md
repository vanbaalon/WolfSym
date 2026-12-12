# product_log

> `product_log(z)`  
> the principal Lambert W function W_0(z).
>
> `product_log(k, z)`  
> the branch k.

*Module:* `wolfsymb`

## Details

- W_k(z) solves w exp(w) = z (Mathematica ProductLog[k, z]); productLog(z) is k = 0. Exact values: W_0(0) = 0, W_0(e) = 1, W_0(-1/e) = W_-1(-1/e) = -1, W_0(-pi/2) = i pi/2, W_0(2 log 2) = log 2. productLog is a kernel function: Mathematica's ProductLog is read as it, `diff` gives W/(z (1 + W)), `N` evaluates it with Arb (principal cut (-inf, -1/e]), and `integrate` substitutes w = W(u) for integrands in W(a + b x) or W(a x^n) (`int W(x) dx = x (W + 1/W - 1)`).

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

```ws
N(productLog(1), 20)
```
```text
0.56714329040978387300
```

```ws
integrate(1/productLog(x)^2, x)
```
```text
2 * expIntegralEi(productLog(x)) - x / productLog(x)^2
```

## Returns

Expr (declared function productLog)

## Errors

- `E_UNSUPPORTED_DOMAIN`: no method applies, a candidate cannot be verified, or the domain is not decided

## Related functions

[`product_log_numeric`](product_log_numeric.md) · [`product_log_derivative`](product_log_derivative.md) · [`solve_transcendental`](solve_transcendental.md)

## Guides

[Transcendental and radical equations](guide-transcendental-solve.md)

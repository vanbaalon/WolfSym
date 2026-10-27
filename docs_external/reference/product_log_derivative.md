# product_log_derivative

> `product_log_derivative(k, z)`  
> W_k(z) / (z (1 + W_k(z))).

*Module:* `wolfsymb`

## Details

- The derivative of the declared head productLog, as a helper (declared functions carry no kernel derivative rule).

## Examples

### Basic examples

```python
product_log_derivative(0, a)
```
```text
= productLog(a) / (a * (productLog(a) + 1))
```

## Returns

Expr

## Errors

- `E_UNSUPPORTED_DOMAIN`: no method applies, a candidate cannot be verified, or the domain is not decided

## Related functions

[`product_log`](product_log.md)

## Guides

[Transcendental and radical equations](guide-transcendental-solve.md)

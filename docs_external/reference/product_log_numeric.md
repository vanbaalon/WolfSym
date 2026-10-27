# product_log_numeric

> `product_log_numeric(k, z=None, digits=30)`  
> a ball with `digits` digits for W_k(z) (Arb acb_lambertw).

*Module:* `wolfsymb`

## Details

- z is an int, Fraction, complex with rational parts or a closed exact expression.

## Examples

### Basic examples

```python
product_log_numeric(0, 1)
```
```text
= 0.567143290409783872999968662210
```

```python
product_log_numeric(-1, Fraction(-1, 10), 20)
```
```text
= -3.5771520639572972184
```

z as a keyword, with the number of digits:


```python
product_log_numeric(0, z=1, digits=40)
```
```text
= 0.5671432904097838729999686622103555497538
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` |  | `None` |  |
| `digits` | int | `30` | W_k(z) as a ball with ``digits`` digits (Arb ``acb_lambertw``); z may be an int, a Fraction, a complex number with rational parts, or a closed exact expression. |

## Returns

Ball

## Errors

- `E_UNSUPPORTED_DOMAIN`: no method applies, a candidate cannot be verified, or the domain is not decided

## Related functions

[`product_log`](product_log.md)

## Guides

[Transcendental and radical equations](guide-transcendental-solve.md)

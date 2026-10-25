# fderiv

> `fderiv(u, seq(k1, k2, ...), a1, a2, ...)`  
> the derivative of u of orders k1, k2, ... at the point (a1, a2, ...).

*Module:* `wolfsymb.script`

## Details

- This is what `u'(0)` and `u''(1)` mean for a one-variable function. `u` may be a defined function or an undefined one (a symbolic derivative at the point is returned). One order is needed per argument.

## Examples

### Basic examples

```ws
u(x) := x^3
fderiv(u, seq(1), 2)
fderiv(u, seq(2), 2)
```
```text
12
12
```

### Undefined function

```ws
fderiv(w, seq(2), 0)
w''(0)
```
```text
w''(0)
w''(0)
```

## Related functions

[`diff`](diff.md)

## Guides

[Scripts: the language](guide-script-language.md)

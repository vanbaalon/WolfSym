# assuming

> `assuming(conditions, body)`  
> the value of body, simplified once more with the conditions' names positive when body ends in `simplify(...)`.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Assuming[x > 0, Simplify[...]]`. The conditions `x > 0` (joined with `&&`) make the names positive for this one result only; other kinds of conditions are accepted and only documentation.
- If body is not a call of `simplify`, its value is returned unchanged.

## Examples

### Basic examples

```ws
assuming(x > 0, simplify(sqrt(x^2)))
simplify(sqrt(x^2))
```
```text
x
sqrt(x^2)
```

### Several names

```ws
assuming(a > 0 && b > 0, simplify(sqrt(a^2 b^2)))
```
```text
a * b
```

## Related functions

[`assume`](assume.md) · [`simplify`](simplify.md)

## Guides

[Scripts: the language](guide-script-language.md)

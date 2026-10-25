# assume

> `assume(r > 0, M > 0)`  
> makes the names positive symbols for the rest of the script.

*Module:* `wolfsymb.script`

## Details

- Each argument must have the form `name > 0` or `name >= 0`. Afterwards `simplify`, `sqrt` identities and `integrate` use the assumption: `simplify(sqrt(r^2))` is `r`.
- Mathematica: `$Assumptions = r > 0`; the scoped version is `assuming`. An isolated function can carry its own assumption: `f(r) := ... @ assume(r > 0)`.
- Only positivity of a bare name is supported; other conditions raise an error.

## Examples

### Basic examples

```ws
simplify(sqrt(r^2))
assume(r > 0)
simplify(sqrt(r^2))
simplify(sqrt(s^2))
```
```text
sqrt(r^2)
r
sqrt(s^2)
```

### Several names

```ws
assume(M > 0, b > 0)
simplify(sqrt(M^2 b^2))
```
```text
M * b
```

## Related functions

[`assuming`](assuming.md) · [`simplify`](simplify.md)

## Guides

[Scripts: the language](guide-script-language.md)

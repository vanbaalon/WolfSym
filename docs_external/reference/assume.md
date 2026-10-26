# assume

> `assume(r > 0, M > 0)`  
> adds persistent facts to this interpreter.

*Module:* `wolfsymb.script`

## Details

- Each argument is a condition: `x > 0` (positive), `x >= 0` (nonnegative), `x < 0` (negative), `x <= 0` (nonpositive), the mirrored forms, rational intervals, exclusions, or `element(x, reals | integers | complexes)`. Several conditions are separated by commas or `&&`. Afterwards `simplify`, `sqrt` identities and `integrate` use the assumption: `simplify(sqrt(r^2))` is `r`, and `simplify(sqrt(x^2))` is `-x` after `assume(x < 0)`.
- Mathematica: `$Assumptions = r > 0`; the scoped version is `assuming`. The attribute `@ assume(...)` works on any expression and follows a function's parameter: after `R(r) := simplify(sqrt(r^2)) @ assume(r > 0)`, `R(q)` is `q` for any argument q.
- Composite constraints are retained as residual conditions; only conservative algebraic/interval consequences are inferred. Supported contradictions raise E_ASSUMPTION.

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

### Other conditions

```ws
assume(x < 0 && element(n, integers))
simplify(sqrt(x^2))
```
```text
-x
```

### As an attribute

```ws
R(r) := simplify(sqrt(r^2)) @ assume(r > 0)
R(q)
simplify(sqrt(q^2))
```
```text
q
sqrt(q^2)
```

## Related functions

[`assuming`](assuming.md) · [`simplify`](simplify.md)

## Guides

[Scripts: the language](guide-script-language.md)

# solveFor

> `solveFor(eq, u)`  
> the solution of the equation eq for u: a single value, or a list of values if there are several.

*Module:* `wolfsymb.script`

## Details

- Like Mathematica's `u /. First[Solve[eq, u]]`, but returning the value itself rather than a rule list. One solution is returned bare, several as a list (`solveFor(x^2 = 4, x)` is `{2, -2}`). No solution is an error. The right side may be omitted by writing the equation in zero form.
- Equations are solved by `solve`; the other symbols stay as parameters.

## Examples

### Basic examples

```ws
solveFor(2x + 3 = 7, x)
solveFor(a x + b = c, x)
```
```text
2
(c - b) / a
```

### Scope

```ws
solveFor(x^2 = 4, x)
solveFor(x + y = 3, y)
```
```text
{2, -2}
3 - x
```

## Related functions

[`solve`](solve.md) · [`zeroForm`](zeroForm.md) · [`dsolve`](dsolve.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)

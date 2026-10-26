# assuming

> `assuming(conditions, body)`  
> script form: evaluate and refine the body under scoped facts.
>
> `with assuming(*conditions): ...`  
> Python context manager: scoped facts for refinement, simplification, solve and integrate.

*Module:* `wolfsymb.assumptions`

## Details

- Facts are active before the body evaluates. Nested scopes intersect; contradictions raise E_ASSUMPTION and exceptions restore the outer scope.
- Native symbol flags and immutable fact fingerprints separate cache entries. Scopes do not declare global symbols or leak into another interpreter/thread.
- Unknown conditions remain residual constraints; they are not silently ignored or treated as a general satisfiability proof.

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

```python
from wolfsymb import assuming, refine, sqrt, symbol
x = symbol('x')
with assuming('x<0'):
    result = refine(sqrt(x*x))
result
```
```text
= -x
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

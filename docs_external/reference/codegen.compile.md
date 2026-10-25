# codegen.compile

> `codegen.compile(outputs, inputs, complex=False, jacobian=False, flags=("-O3",))`  
> the compiler behind `compile_expressions`: C code generation, system compiler, cached shared library.

*Module:* `wolfsymb.codegen`

## Details

- Same function as `compile_expressions`; see that page for the details.
- `flags` are passed to the C compiler (`$CC`, default `cc`); the cache key includes the source, the flags and the platform.

## Examples

### Basic examples

```python
f = codegen.compile([x*y, x + y], [x, y])
f([3.0, 4.0])
```
```text
= [12.  7.]
```

```python
codegen.compile(x*y, [x, y]).operations
```
```text
= 1
```

### Options

```python
g = codegen.compile(x**2*y, [x, y], jacobian=True, flags=('-O2',))
g([[1.0, 2.0]])
```
```text
= (array([[2.]]), array([[[4., 1.]]]))
```

```python
f = codegen.compile([x**2 + 1], [x], complex=False)
f
```
```text
= CompiledFunction(1 inputs, 1 outputs, 2 operations)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `complex` | bool | `False` | complex instead of real arithmetic |
| `jacobian` | bool | `False` | When True the compiled function also evaluates the Jacobian d outputs / d inputs and returns the pair (values, jacobian) with jacobian of shape (n, outputs, inputs); False (default) returns the values only. |
| `flags` |  | `"('-O3',)"` | Tuple of C compiler flags passed to the system compiler (the one named by CC, else cc) when building the shared library (default ('-O3',)); the flags are part of the cache key, so changing them forces a rebuild. |

## Algorithms and credits

- Straight-line program over the expressions' shared DAG: hash-consing makes common subexpressions
  identical nodes, and one post-order traversal over all outputs defines each node once (no separate
  CSE pass). Integer powers become binary-powering multiplication chains (D. E. Knuth, *The Art of
  Computer Programming*, vol. 2, §4.6.3), exponents ±½ become `sqrt`. Exact rationals are emitted as
  correctly rounded doubles.
- The Jacobian (`jacobian=True`) is computed symbolically by forward-mode differentiation on the shared
  graph (`jacobian`) and compiled into the same program, so value and derivative code share subexpressions.
- Mathematica analogues: `Compile`, `Experimental`OptimizeExpression`, `CForm`.

## Related functions

[`compile_expressions`](compile_expressions.md) · [`CompiledFunction`](CompiledFunction.md) · [`generate_code`](generate_code.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)

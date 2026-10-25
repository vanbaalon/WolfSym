# compile_expressions

> `compile_expressions(outputs, inputs)`  
> compiles expressions with the system C compiler into a `CompiledFunction` for fast batch evaluation in double precision.
>
> `compile_expressions(outputs, inputs, jacobian=True)`  
> also returns the Jacobian of the outputs with respect to the inputs.
>
> `compile_expressions(outputs, inputs, complex=True)`  
> double complex arithmetic.

*Module:* `wolfsymb`

## Details

- The top-level name of `wolfsymb.codegen.compile` (renamed to avoid Python's built-in `compile`).
- Mathematica: `Compile[{x, y}, expr, CompilationTarget -> "C"]`.
- The C program of `generate_code` is compiled with `$CC` (default `cc`) and `flags=("-O3",)` into a shared library cached by content in `$WOLFSYMB_CACHE` (default: a `wolfsymb-codegen` directory in the temporary directory); recompiling the same expressions loads the cached library.
- `jacobian=True` differentiates symbolically (forward mode, `jacobian`) and compiles values and derivatives in one program.
- Needs NumPy and a C compiler at run time.

## Examples

### Basic examples

```python
f = compile_expressions([x**2*y + sin(x), x*y], [x, y])
f
```
```text
= CompiledFunction(2 inputs, 2 outputs, 5 operations)
```

```python
f([[1.0, 2.0], [0.5, 0.25]])
```
```text
= [[2.84147098 2.        ]
 [0.54192554 0.125     ]]
```

### Options

```python
g = compile_expressions(x**2*y, [x, y], jacobian=True)
g([1.0, 2.0])
```
```text
= (array([2.]), array([[4., 1.]]))
```

```python
h = compile_expressions(sqrt(x)*exp(I*x), [x], complex=True)
h([1.0])
```
```text
= [0.54030231+0.84147098j]
```

```python
fn = compile_expressions([x**2 + 1], [x], flags=('-O1',))
fn
```
```text
= CompiledFunction(1 inputs, 1 outputs, 2 operations)
```

### Properties and relations

Agrees with exact evaluation:


```python
f = compile_expressions(x**3 - 2*x, [x])
float(f([1.5])[0]) == float(Fraction(3, 2)**3 - 3)
```
```text
= True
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

[`codegen.compile`](codegen.compile.md) · [`CompiledFunction`](CompiledFunction.md) · [`generate_code`](generate_code.md) · [`jacobian`](jacobian.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)

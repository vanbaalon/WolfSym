# run_script

> `run_script(path)`  
> runs a .ws file and returns the interpreter (`passed`, `failed`, `env`).
>
> `wolfsymb.script.run_text(text)`  
> runs script text.
>
> `wolfsymb run a.ws b.ws`  
> the command line: each file in its own process; the exit code is 1 when a check failed, 2 on an error.

*Module:* `wolfsymb`

## Details

- Statements: `"text"` (narration), `name := expr`, `f(x, y) := expr` (body evaluated at each call), `expr` (printed), `check(lhs = rhs)` or `check(condition)`, `show(a, ...)`, `assume(r > 0)` (positive symbols). A statement continues while brackets are open or the line ends with an operator or comma.
- Values: expressions, lists (`list(a, b)`, nested lists as matrices), equations `a = b`, rules `a -> b`, metrics, algebras (`algebra(list(gens), list(relations))` binds the generator names), tensor heads and indices (`indices(L, a, b)` binds index names).
- An unbound name is a symbol; an unbound name applied to arguments, `A(r)`, is an unknown function. Function declarations live in the default context, so scripts run in one process share them.
- Errors stop the run with the file name, line number and statement.

## Examples

### Basic examples

```python
from wolfsymb.script import run_text
it = run_text('f(x) := x^3\ncheck(diff[x](f(x)) = 3*x^2)\nintegrate[x : 0 .. 1](f(x))')
```
```text
  ✓ check(diff[x](f(x)) = 3*x^2)
  » integrate[x : 0 .. 1](f(x))
    1/4
```

### Options

```python
import io, os, tempfile
path = os.path.join(tempfile.mkdtemp(), 'demo.ws')
open(path, 'w').write('2 + 3\n')
buf = io.StringIO()
run_script(path, out=buf, echo=True)
buf.getvalue()
```
```text
=   » 2 + 3
    5

```

```python
buf2 = io.StringIO()
run_script(path, out=buf2, echo=False)
buf2.getvalue()
```
```text
= 
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `out` |  | `None` | Text stream (any object with write) that receives the script's output; None (default) writes to sys.stdout. |
| `echo` | bool | `True` | When True (default) the value of every bare expression statement is printed as '» source' followed by the indented value; False suppresses these lines (output of show and print statements is kept). |

## Related functions

[`integrate`](integrate.md) · [`dsolve`](dsolve.md) · [`Metric`](Metric.md) · [`euler_lagrange`](euler_lagrange.md)

## Guides

[Scripts (.ws): derivations in FacetIR syntax](guide-scripts.md)

# function

> `function(name, arity)`  
> the user function head `name` taking `arity` arguments (default context).
>
> `function(name, arity, context=ctx)`  
> the head declared in the context `ctx`.

*Module:* `wolfsymb`

## Details

- A head is identified by name and arity. Re-declaring with the same arity returns the same head; a different arity raises `DeclarationConflictError`. The arity must be non-negative; calling the head with another number of arguments raises `ArityError`.
- Built-in names return the built-in head: `exp`, `log`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh`, `asin`, `acos`, `atan`, `asinh`, `acosh`, `atanh`, `Gamma`, `zeta`, `polygamma` (arity 2). Their arity is fixed. The variadic heads `mzv`, `eta`, `hpl`, `mpl` and `ncmul` return the variadic head.
- Function names follow the symbol rule `[A-Za-z][A-Za-z0-9]*`.
- Calling a head returns an `Expr` (a `call` node); Python ints and `Fraction`s are converted, floats raise `ExactnessError`. Only arity checks and the exact L0 rules of built-ins apply: user functions are never evaluated.
- Derivatives of user functions are heads too (`Derivative[n1, ..., nk][f]`), printed in FacetIR as `diff[x](f(x))` when the arguments are distinct symbols and `fderiv(f, seq{...}, args...)` otherwise.
- `parse` declares unknown function names automatically (unless `strict=True`).
- Mathematica: a symbol used as a head, `f[x]`; SymPy: `Function("f")`.

## Examples

### Basic examples

```python
phi = function('phi', 2)
phi(x, y**2) + f(x)
```
```text
= f(x) + phi(x, y^2)
```

```python
diff(f(x**2), x)
```
```text
= 2 * x * f'(x^2)
```

### Scope

A head of arity 0:


```python
function('c0', 0)()
```
```text
= c0()
```

Built-in names give the built-in head (with its L0 rules):


```python
function('sin', 1)(-x)
```
```text
= -sin(x)
```

A derivative at a non-symbol argument:


```python
substitute(diff(f(x), x), {x: 0})
```
```text
= f'(0)
```

### Properties and relations

```python
function('f', 1) is f
```
```text
= True
```

```python
f.name, f.arity, f.is_builtin
```
```text
= ('f', 1, False)
```

### Possible issues

```python
# raises
f(x, y)
```
```text
! ArityError: 'f' takes 1 argument(s), got 2
```

```python
# raises
function('f', 2)
```
```text
= <wolfsymb.FunctionHead f/2>
```

```python
# raises
function('exp', 2)
```
```text
! DeclarationConflictError: 'exp' is a built-in function of arity 1
```

User functions are not evaluated, even at numbers:


```python
f(0) + f(0)
```
```text
= 2 * f(0)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |

## Algorithms and credits

- Hash-consing (maximal sharing of structurally equal nodes): A. P. Ershov, *On programming of
  arithmetic operations*, Commun. ACM 1 (1958); E. Goto, *Monocopy and associative algorithms in an
  extended Lisp*, Univ. Tokyo TR 74-03 (1974); J.-C. Filliâtre, S. Conchon, *Type-safe modular
  hash-consing*, ML Workshop 2006, [doi:10.1145/1159876.1159880](https://doi.org/10.1145/1159876.1159880).
  WolfSymb interns every node in a sharded hash table of its context, with reference counts (a node
  is freed when its last reference goes).
- Node hashes are seedless and address-free (FNV-1a for strings, a SplitMix64-style finaliser for
  mixing: G. L. Steele, D. Lea, C. H. Flood, *Fast splittable pseudorandom number generators*,
  OOPSLA 2014, [doi:10.1145/2660193.2660195](https://doi.org/10.1145/2660193.2660195)), so they are
  identical across runs and machines.

## Related functions

[`FunctionHead`](FunctionHead.md) · [`symbol`](symbol.md) · [`parse`](parse.md) · [`diff`](diff.md) · [`Expr.head`](Expr.head.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

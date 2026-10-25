# symbols

> `symbols("x y z")`  
> a tuple of symbols, in the order given (spaces or commas separate names).
>
> `symbols(names, context=ctx, **assumptions)`  
> the symbols in `ctx`, all with the same assumptions.

*Module:* `wolfsymb`

## Details

- Equivalent to `tuple(symbol(n, context, **assumptions) for n in names.split())`, with commas accepted as separators.
- A single name still returns a tuple: `(t,) = symbols("t")`.
- SymPy: `symbols("x y z")`; Mathematica has no equivalent (symbols exist on first use).

## Examples

### Basic examples

```python
a, b, c = symbols('a b c')
(a + b)*c
```
```text
= c * (a + b)
```

### Scope

```python
symbols('u,v, w')
```
```text
= (u, v, w)
```

```python
n, m = symbols('n m', integer=True)
n.assumptions == m.assumptions
```
```text
= True
```

```python
symbols('t')
```
```text
= (t,)
```

### Possible issues

```python
# raises
symbols('x1 x_2')
```
```text
! DeclarationConflictError: invalid symbol name 'x_2': use letters and digits, starting with a letter ('_' marks an index in FacetIR)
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

[`symbol`](symbol.md) · [`function`](function.md) · [`Expr`](Expr.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

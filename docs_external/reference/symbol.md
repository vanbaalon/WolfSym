# symbol

> `symbol(name)`  
> the scalar symbol called `name` in the default context.
>
> `symbol(name, context=ctx)`  
> the symbol in the context `ctx`.
>
> `symbol(name, real=True, positive=True, ...)`  
> a symbol with assumptions.

*Module:* `wolfsymb`

## Details

- A symbol is identified by (name, assumptions, context): calling `symbol` twice with the same data gives the same interned node, so `symbol("x") == symbol("x")` and the hashes agree.
- Names match `[A-Za-z][A-Za-z0-9]*`. The underscore is reserved for FacetIR indices (`a_k`), and `I`, `pi`, `inf` and `EulerGamma` are protected; both raise `DeclarationConflictError`.
- Assumptions: `real`, `positive`, `negative`, `nonnegative`, `nonzero`, `integer`, each given as `=True` (negated assumptions are not supported). They are closed under implication (`positive` adds `real`, `nonzero`, `nonnegative`; `negative` adds `real`, `nonzero`; `nonnegative` and `integer` add `real`). Contradictory or unknown assumptions raise `AssumptionError`.
- Symbols with different assumptions are different symbols: `symbol("x", real=True) != symbol("x")`.
- The L0 normal form does not use assumptions (`sqrt(a^2)` stays for positive `a`); in v0.1 they are read only by `limit`, to fix the sign of a lone symbol coefficient.
- Mathematica: `Symbol["x"]`; assumptions correspond to `$Assumptions`-style facts attached to the symbol.

## Examples

### Basic examples

```python
a = symbol('a')
a**2 + 1
```
```text
= a^2 + 1
```

```python
symbol('x') == x
```
```text
= True
```

### Scope

Assumptions are closed under implication:


```python
symbol('p', positive=True) == symbol('p', positive=True, real=True, nonzero=True)
```
```text
= True
```

... and are part of the identity:


```python
symbol('p', positive=True) == symbol('p')
```
```text
= False
```

A symbol in another context:


```python
symbol('x', context=context(metric='mostly-minus')).context.conventions
```
```text
= {'metric': 'mostly-minus'}
```

### Applications

The sign of a positive symbol decides a limit:


```python
a = symbol('a', positive=True)
limit(a*x, x, oo)
```
```text
= oo
```

```python
limit(y*x, x, oo)
```
```text
= Unknown
```

### Properties and relations

symbols() makes several at once:


```python
symbols('a b c') == (symbol('a'), symbol('b'), symbol('c'))
```
```text
= True
```

### Possible issues

```python
# raises
symbol('a_k')
```
```text
! DeclarationConflictError: invalid symbol name 'a_k': use letters and digits, starting with a letter ('_' marks an index in FacetIR)
```

```python
# raises
symbol('pi')
```
```text
! DeclarationConflictError: 'pi' is reserved for a built-in constant
```

```python
# raises
symbol('t', positive=True, negative=True)
```
```text
! AssumptionError: a symbol cannot be both positive and negative
```

The name E is not protected: symbol('E') is a plain symbol, while the constant E is exp(1):


```python
symbol('E') == E
```
```text
= False
```

Assumptions do not simplify L0 forms:


```python
a = symbol('a', positive=True)
sqrt(a**2)
```
```text
= sqrt(a^2)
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

[`symbols`](symbols.md) · [`function`](function.md) · [`context`](context.md) · [`Expr`](Expr.md) · [`free_symbols`](free_symbols.md) · [`substitute`](substitute.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

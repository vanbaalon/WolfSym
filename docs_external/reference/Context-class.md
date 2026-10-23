# Context

> `Context`  
> the class of contexts: immutable settings that every expression belongs to.

*Module:* `wolfsymb`

## Details

- Attributes: `id` (a stable string `ctx:…` derived from the settings), `characteristic` (0 or a word-size prime p, see `context`), `conventions` (a dict of strings) and `live_nodes` (the number of interned nodes currently alive).
- Every expression belongs to exactly one context (`e.context`). Expressions from different contexts are never equal, and combining them raises `ContextMismatchError`.
- Contexts are created by `context(...)`, which returns the same object for the same settings; they live for the whole process. Equality is identity.
- Each context has its own intern table, symbols and function declarations.

## Examples

### Basic examples

```python
c = context(metric='mostly-minus')
c.id, c.conventions
```
```text
= ('ctx:4423e2c0053a9d44', {'metric': 'mostly-minus'})
```

```python
x.context == default_context()
```
```text
= True
```

### Scope

```python
xc = symbol('x', context=c)
xc == x, xc.context is c
```
```text
= (False, True)
```

### Possible issues

```python
# raises
xc + x
```
```text
! ContextMismatchError: expressions from different contexts cannot be combined; use wolfsymb.import_
```

Python numbers adapt to the context; the default-context constants do not:


```python
xc + 1
```
```text
= x + 1
```

```python
# raises
xc * pi
```
```text
! ContextMismatchError: expressions from different contexts cannot be combined; use wolfsymb.import_
```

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

[`context`](context.md) · [`default_context`](default_context.md) · [`symbol`](symbol.md) · [`function`](function.md) · [`deserialize`](deserialize.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

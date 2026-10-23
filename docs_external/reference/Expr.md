# Expr

> `Expr`  
> the class of WolfSymb expressions: immutable, hash-consed nodes of one context.
>
> `a + b, a - b, a * b, a / b, a ** b, -a`  
> arithmetic, through the L0 normal form.

*Module:* `wolfsymb`

## Details

- Node kinds (`e.kind`): `number` (exact elements of Q(i)), `constant` (π, γ_E), `symbol`, `call` (head and arguments), `pow`, `mul` and `add`. The constant e is the call `exp(1)`.
- Every operation returns a new `Expr` built through L0 (see `canonical`); nothing is ever mutated.
- `==` is L0 structural equality: a `bool`, consistent with `hash`, so expressions work as dict keys and set members. Mathematical equality is decided by `equivalent`.
- `bool(e)` raises `TypeError` (the truth value of an expression is ambiguous); `^` raises `TypeError` (use `**`); comparisons `<`, `>` are not defined.
- Python ints and `Fraction`s are converted on the fly; floats and complex numbers raise `ExactnessError` in arithmetic and compare unequal with `==`.
- Attributes: `kind`, `args`, `children`, `context`, `name` (symbols and calls), `head` (calls), `assumptions` (symbols, a bit mask); methods `is_number()`, `is_symbol()`, `to_python()`, `int(e)`.
- `repr` and `str` print in the current syntax (FacetIR Surface by default, see `set_syntax`); in Jupyter, `_repr_latex_` renders LaTeX.
- Expressions pickle and copy (through `serialize`, so the context travels with them): `pickle.dumps(e)`, `copy.deepcopy(e)`; use `import_` to move an expression to another context.

## Examples

### Basic examples

```python
e = (x + 1)**2 / (y - 2) + sin(x)
e
```
```text
= sin(x) + (x + 1)^2 / (y - 2)
```

```python
e.kind, e.args
```
```text
= ('add', [sin(x), (x + 1)^2 / (y - 2)])
```

### Scope

```python
x + 2*(x + y)
```
```text
= 3 * x + 2 * y
```

```python
2*(x + y)
```
```text
= 2 * (x + y)
```

```python
sqrt(12), sqrt(-1)
```
```text
= (2 * sqrt(3), I)
```

```python
{x: 1, symbol('x'): 2}
```
```text
= {x: 2}
```

### Properties and relations

== is structural; equivalent decides mathematical equality:


```python
(x + 1)**2 == x**2 + 2*x + 1
```
```text
= False
```

```python
equivalent((x + 1)**2, x**2 + 2*x + 1)
```
```text
= True
```

### Possible issues

```python
# raises
bool(x)
```
```text
! TypeError: the truth value of an expression is ambiguous; compare with == or use equivalent()
```

```python
# raises
x^2
```
```text
! TypeError: '^' is not exponentiation in Python; use ** for powers
```

```python
# raises
x + 0.5
```
```text
! ExactnessError: Python floats and complex numbers are not converted to exact numbers; use rational(p, q) or I
```

A float is never equal to an expression:


```python
number(2) == 2.0
```
```text
= False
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

- The canonical order depends only on node kind, names, numeric values and structure (never on
  addresses, hash values or declaration order). Terms of a sum are sorted graded-lexicographically,
  highest total degree first (the graded orders of D. Cox, J. Little, D. O'Shea, *Ideals, Varieties,
  and Algorithms*, Springer).
- A cheap normal form applied by every constructor is the classical *automatic simplification* of
  computer algebra systems (J. S. Cohen, *Computer Algebra and Symbolic Computation: Elementary
  Algorithms*, A K Peters 2002).
- Exact numbers are pairs of reduced FLINT rationals (`fmpq`): [FLINT](https://flintlib.org),
  W. B. Hart et al.; integer radicands are split with FLINT's `fmpz_factor`.

## Related functions

[`Expr.kind`](Expr.kind.md) · [`Expr.args`](Expr.args.md) · [`Expr.head`](Expr.head.md) · [`Expr.to_python`](Expr.to_python.md) · [`canonical`](canonical.md) · [`equivalent`](equivalent.md) · [`Context`](Context-class.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

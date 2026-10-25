# context

> `context(**conventions)`  
> the immutable context with these conventions (characteristic 0).
>
> `context(characteristic=p, **conventions)`  
> a context whose polynomial operations work over F_p.
>
> `context()`  
> the default context.

*Module:* `wolfsymb`

## Details

- Idempotent: the same settings return the same `Context` object, so contexts can be created freely.
- Convention values are stored as strings (`context(n=3)` stores `"3"`). The kernel itself reads no convention in v0.1; they label expressions (and their digests and serialisations) for code built on top.
- `characteristic=p` (a word-size prime) makes the polynomial layer work over F_p for expressions of this context: `expand`, `together`, `cancel`, `factor`, `gcd_poly` and `solve_linear` reduce modulo p (an explicit `modulus=` argument takes precedence). Expression constructors still do exact arithmetic over Q(i), so `2 + 5` is `7`, not `0` (as with Mathematica's `Modulus -> p` option). Other values raise `UnsupportedDomainError`.
- Pass the context to `symbol`, `symbols`, `function`, `number`, `rational`, `parse` and `deserialize`.

## Examples

### Basic examples

```python
c = context(metric='mostly-minus')
c
```
```text
= <wolfsymb.Context ctx:4423e2c0053a9d44>
```

```python
context(metric='mostly-minus') is c
```
```text
= True
```

### Scope

```python
context() is default_context()
```
```text
= True
```

```python
context(loops=2).conventions
```
```text
= {'loops': '2'}
```

```python
u = parse('u^2 + I', context=c)
u.context is c
```
```text
= True
```

### Options

```python
c7 = context(characteristic=7)
t = symbol('t', context=c7)
expand((t + 1)**7), factor(t**7 - t)
```
```text
= (t^7 + 1, t * (t + 1) * (t + 2) * (t + 3) * (t + 4) * (t + 5) * (t + 6))
```

Constructors stay exact over Q(i):


```python
t*7 + 2 + 5
```
```text
= 7 * t + 7
```

### Properties and relations

Contexts enter digests: the same text gives different digests


```python
digest(parse('x', context=c)) == digest(x)
```
```text
= False
```

### Possible issues

```python
# raises
context(characteristic=4)
```
```text
! UnsupportedDomainError: the characteristic must be 0 or a word-size prime
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `characteristic` | int | `0` | ``characteristic=p`` (a word-size prime): the polynomial layer (expand, together, cancel, factor, gcd_poly, solve_linear) works over F_p by default for expressions of this context; constructors still do exact arithmetic over Q(i). |

## Related functions

[`Context`](Context-class.md) · [`default_context`](default_context.md) · [`symbol`](symbol.md) · [`parse`](parse.md) · [`digest`](digest.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)

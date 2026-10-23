# QuotientRing.equal

> `R.equal(a, b)`  
> True when a and b are equal in the quotient ring R.

*Module:* `wolfsymb`

## Details

- Same as `R.is_zero(a - b)`.

## Examples

### Basic examples

```python
R.equal(xp + 1/xp, (u + I/2)/g)
```
```text
= True
```

```python
R.equal(xp, xm)
```
```text
= False
```

```python
Q.equal(1/x, x/2)
```
```text
= True
```

## Related functions

[`QuotientRing.is_zero`](QuotientRing.is_zero.md) · [`QuotientRing.reduce`](QuotientRing.reduce.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)

# kronecker_symbol

> `kronecker_symbol(n, m)`  
> the Kronecker symbol (n/m) for any integers.

*Module:* `wolfsymb`

## Details

- Extends the Jacobi symbol to even, zero and negative m.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
kronecker_symbol(3, 8)
```
```text
= -1
```

```python
kronecker_symbol(-1, -1)
```
```text
= -1
```

```ws
kroneckerSymbol(5, 12)
```
```text
-1
```

## Returns

int (-1, 0, 1)

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`jacobi_symbol`](jacobi_symbol.md)

## Guides

[Integers and number theory](guide-number-theory.md)

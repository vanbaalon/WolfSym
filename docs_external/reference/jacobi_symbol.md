# jacobi_symbol

> `jacobi_symbol(n, m)`  
> the Jacobi symbol (n/m), m odd and positive.

*Module:* `wolfsymb`

## Details

- Quadratic reciprocity algorithm; reduces to the Legendre symbol for prime m.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
jacobi_symbol(2, 15)
```
```text
= 1
```

```python
jacobi_symbol(5, 3**100)
```
```text
= 1
```

```ws
jacobiSymbol(2, 7)
```
```text
1
```

## Returns

int (-1, 0, 1)

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`kronecker_symbol`](kronecker_symbol.md) · [`power_mod`](power_mod.md)

## Guides

[Integers and number theory](guide-number-theory.md)

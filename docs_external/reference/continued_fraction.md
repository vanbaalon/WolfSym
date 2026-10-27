# continued_fraction

> `continued_fraction(x, n=None)`  
> the continued fraction terms of x.

*Module:* `wolfsymb`

## Details

- A rational gives the finite expansion exactly. A quadratic irrational (an exact expression in Q(sqrt d)) gives [a0, ..., ak, [period]] exactly, as Mathematica's {a0, {period}}; with n a flat list of n terms. Other real constants (pi, E) need n and are certified with Arb balls.
- Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.

## Examples

### Basic examples

```python
continued_fraction(Fraction(415, 93))
```
```text
= [4, 2, 6, 7]
```

```python
continued_fraction((1 + sqrt(5))/2)
```
```text
= [1, [1]]
```

```python
continued_fraction(sqrt(23), 7)
```
```text
= [4, 1, 3, 1, 8, 1, 3]
```

```python
continued_fraction(pi, 8)
```
```text
= [3, 7, 15, 1, 292, 1, 1, 1]
```

```python
continued_fraction(pi, n=8)
```
```text
= [3, 7, 15, 1, 292, 1, 1, 1]
```

```ws
continuedFraction(sqrt(2))
```
```text
{1, {2}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `n` |  | `None` | ``(1 + sqrt(5))/2``) gives the periodic form ``[a0, ..., ak, [period]]`` exactly (Mathematica's ``{a0, {period}}`` layout); with ``n`` the first n terms as a flat list. - Another real constant (``pi``, ``E``) needs ``n``; the terms are certified with Arb balls. Example: ``continued_fraction(Fraction(415, 93))`` returns ``[4, 2, 6, 7]``. |

## Returns

list of int; periodic: [a0, ..., [period]]

## Errors

- `E_EXACTNESS`: a float or ball was given
- `E_UNSUPPORTED_DOMAIN`: the argument is outside the function's domain

## Related functions

[`from_continued_fraction`](from_continued_fraction.md) · [`convergents`](convergents.md)

## Guides

[Integers and number theory](guide-number-theory.md)

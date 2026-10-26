# hyper

> `hyper(a_list, b_list, z)`  
> the hypergeometric function pFq(a; b; z) as a head (0F1, 1F1, 2F1 or hypergeometricPFQ).
>
> `hyper(a_list, b_list, z, regularized=True)`  
> the regularized form pFq/∏Γ(b).

*Module:* `wolfsymb`

## Details

- The entry point of the hypergeometric engine (`wolfsymb.hypergeom`); nothing is expanded or evaluated. The ordinary function at a lower-parameter pole is a valid expression; it raises `ParameterPole` only when evaluated.

## Examples

### Basic examples

```python
hyper([a, b], [c], x)
```
```text
= hypergeometric2F1(a, b, c, x)
```

```python
hyper([1, 2, 3], [4, 5], x)
```
```text
= hypergeometricPFQ(3, 2, 1, 2, 3, 4, 5, x)
```

```python
hyper([], [], x)
```
```text
= hypergeometricPFQ(0, 0, x)
```

### Options

```python
hyper([1, 1], [0], x, regularized=True)
```
```text
= hypergeometric2F1Regularized(1, 1, 0, x)
```

### Scripts

```ws
hyper({1, 1}, {2}, x)
hyper({1, 1}, {0}, x, true)
```
```text
hypergeometric2F1(1, 1, 2, x)
hypergeometric2F1Regularized(1, 1, 0, x)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `regularized` | bool | `False` | the regularized function pFq / prod Gamma(b_j) |

## Returns

An expression: the head (L0 folds only z = 0 and a zero upper parameter).

## Algorithms and credits

- Values: F. Johansson, "Computing hypergeometric functions rigorously", ACM Trans. Math. Softw. 45 (2019),
  [arXiv:1606.06977](https://arxiv.org/abs/1606.06977); FLINT/Arb `acb_hypgeom_0f1`, `_1f1`, `_u`, `_2f1`
  (with the flags for exact integer parameter differences), `_pfq`.
- Conventions and identities: NIST DLMF chapters 13 (Kummer), 15 (Gauss), 16 (generalized), 10 (Bessel),
  [dlmf.nist.gov](https://dlmf.nist.gov); Mathematica's documentation of Hypergeometric2F1 etc.
- Oracle: Mathematica 15.0.1 (tests/fixtures/hypergeom/reference.json, 341 points, 50 digits).

## Related functions

[`hyper_eval`](hyper_eval.md) · [`hyper_simplify`](hyper_simplify.md) · [`hypergeometricPFQ`](hypergeometricPFQ.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)

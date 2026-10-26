# hyper_eval

> `hyper_eval(expr, z=None, digits=30, substitutions=None)`  
> a HyperResult: the value (a certified ball, or the exact number), its trust label, the plan.

*Module:* `wolfsymb`

## Details

- Trust: `symbolically_certified` when the expression folds to an exact number (e.g. a regularized function at z = 0), `numerically_enclosed` for an Arb ball (`heuristic` only for an estimated tail).
- The plan names the method per head: the Arb routine and its integer-difference flags, an exact polynomial sum for a terminating series, Gauss's sum at z = 1, the shifted series of a regularized function at a pole, or why there is no certified method (HG3/HG4 continuation).
- Initial version (HG-01): the principal sheet only; continuation paths and the stable shift planner come with HG3/HG2.

## Examples

### Basic examples

```python
res = hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(1, 5), x), z=3)
res.value, res.trust
```
```text
= (Ball(real='-0.732757968130532859488002091513', imag='-0.675166690322385102319061462218', radius=2.8525115434106733e-38, _re=-0.7327579681305328, _im=-0.6751666903223851, certified=True), 'numerically_enclosed')
```

```python
print(hyper_eval(hypergeometric2F1(Fraction(1, 3), Fraction(4, 3), Fraction(1, 5), Fraction(1, 2))).plan.explain())
```
```text
1. hypergeometric2F1(1/3, 4/3, 1/5, 1/2): acb_hypgeom_2f1 with the exact-integer-difference flags AB; transformations and continuation chosen by Arb (cut z in (1, inf), continuous from below)
precision: 30 digits requested (Arb escalates the working precision until the ball is that accurate)
```

### Options

```python
hyper_eval(hyper([1, 1], [0], x, regularized=True), z=0, digits=80).equals_exact(0)
```
```text
= True
```

```python
hyper_eval(hyper([a, 1], [2], x), substitutions={a: 1, x: Fraction(1, 2)}, digits=20).value
```
```text
= 1.3862943611198906188
```

### Possible issues

```python
# raises: the ordinary function at a pole raises; the regularized one is finite
hyper_eval(hypergeometric2F1(1, 1, 0, x), z=Fraction(1, 2))
```
```text
! ParameterPole: hypergeometric2F1: the lower parameter 0 is a pole of the ordinary function (the series reaches a zero denominator before it terminates); hypergeometric2F1Regularized is finite there
```

### Scripts

```ws
hyperEval(hyper({1/2, 1/2}, {1}, 1/3), 20)
```
```text
1.1038457727972122543
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` | number \| None | `None` | the value of the heads' argument |
| `digits` | int | `30` | significant digits of the ball |
| `substitutions` | Mapping \| None | `None` | values of symbols, substituted first |

## Returns

HyperResult(value, trust, plan, digits, sheet='principal', warnings); plan.explain() is readable; equals_exact(v) tests an exact value.

## Errors

- `E_PARAMETER_POLE`: a pole of the ordinary function
- `E_NO_CERTIFIED_METHOD`: no certified method yet

## Algorithms and credits

- Values: F. Johansson, "Computing hypergeometric functions rigorously", ACM Trans. Math. Softw. 45 (2019),
  [arXiv:1606.06977](https://arxiv.org/abs/1606.06977); FLINT/Arb `acb_hypgeom_0f1`, `_1f1`, `_u`, `_2f1`
  (with the flags for exact integer parameter differences), `_pfq`.
- Conventions and identities: NIST DLMF chapters 13 (Kummer), 15 (Gauss), 16 (generalized), 10 (Bessel),
  [dlmf.nist.gov](https://dlmf.nist.gov); Mathematica's documentation of Hypergeometric2F1 etc.
- Oracle: Mathematica 15.0.1 (tests/fixtures/hypergeom/reference.json, 341 points, 50 digits).

## Related functions

[`hyper`](hyper.md) · [`evaluate`](evaluate.md) · [`hyper_simplify`](hyper_simplify.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)

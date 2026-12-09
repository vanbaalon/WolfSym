# feynman_de.transport

> `transport(A, x, path, initial=None, digits=30, values=None)`  
> the certified transport matrix T with I(end) = T I(start) along a polygonal path, as rows of complex balls.
>
> `transport([A1, A2, ...], [x, y, ...], [[x0, y0], [x1, y1], ...])`  
> the same for a Pfaffian system ∂I/∂x_i = A_i I in several variables.

*Module:* `wolfsymb.feynman_de`

## Details

- The system is put over a common denominator and integrated by Taylor steps inside the discs of convergence, with a rigorous tail bound from the residual (Cauchy majorants), in ball arithmetic with precision raised until `digits` digits are certified.
- Parameters such as ε must be given numeric values (values={eps: rational(1, 3)}); for the ε-expansion transport the ε-form solution order by order, or transport at several ε values.
- Paths fix the branch: going around a singular point gives the monodromy. A segment through a singular point is refused.

## Examples

### Basic examples

```python
transport([[0, 0], [1/x, 0]], x, [1, 3], digits=20)
```
```text
= [[CBall([1.0 +/- 1.42e-47] + [+/- 1.42e-47]*I), CBall([+/- 9.66e-48] + [+/- 9.66e-48]*I)], [CBall([1.09861228866810969139524523692252570464749056 +/- 5.47e-45] + [+/- 9.08e-46]*I), CBall([1.0 +/- 6.21e-46] + [+/- 6.21e-46]*I)]]
```

```python
# x^ε around the origin through the upper half plane
transport([[eps/x]], x, [1, I, -1], digits=20, values={eps: rational(1, 3)})
```
```text
= [[CBall([0.49999999999999999999999999999999999999999999 +/- 4.08e-44] + [0.86602540378443864676372317075293618347140261 +/- 3.74e-44]*I)]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `initial` |  | `None` |  |
| `digits` | int | `30` | correct significant digits of numerical results |
| `values` |  | `None` |  |

## Algorithms and credits

- Canonical (ε-form) differential equations: J. M. Henn, *Multiloop integrals in dimensional regularization made
  simple*, [arXiv:1304.1806](https://arxiv.org/abs/1304.1806); *Lectures on differential equations for Feynman
  integrals*, [arXiv:1412.2296](https://arxiv.org/abs/1412.2296) (the one-loop box example).
- Reduction to ε-form: R. N. Lee, *Reducing differential equations for multiloop master integrals*,
  [arXiv:1411.0911](https://arxiv.org/abs/1411.0911) (the constant ε-factorising gauge implemented here);
  *Libra*, [arXiv:2012.00279](https://arxiv.org/abs/2012.00279); R. N. Lee, A. A. Pomeransky,
  [arXiv:1707.07856](https://arxiv.org/abs/1707.07856); *Fuchsia*, O. Gituliar, V. Magerya,
  [arXiv:1701.04269](https://arxiv.org/abs/1701.04269) (the balances, Fuchsification and normalisation follow Fuchsia's
  algorithm); *epsilon*, M. Prausa, [arXiv:1701.00725](https://arxiv.org/abs/1701.00725);
  *CANONICA*, C. Meyer, [arXiv:1611.01087](https://arxiv.org/abs/1611.01087), [arXiv:1705.06252](https://arxiv.org/abs/1705.06252).
- Certified numerical transport (implemented here on the Pfaffian kernel of the hypergeometric engine): M. Mezzarobba,
  *Rigorous multiple-precision evaluation of D-finite functions*, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967),
  and *NumGfun*, [arXiv:1002.3077](https://arxiv.org/abs/1002.3077); FLINT/Arb ball arithmetic (F. Johansson).
- Other numerical approaches to Feynman DEs: F. Moriello, [arXiv:1907.13234](https://arxiv.org/abs/1907.13234); *DiffExp*,
  M. Hidding, [arXiv:2006.05510](https://arxiv.org/abs/2006.05510); *AMFlow*, X. Liu, Y.-Q. Ma,
  [arXiv:2201.11669](https://arxiv.org/abs/2201.11669); M. Mezzarobba, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967).

## Related functions

[`feynman_de.solve_canonical`](feynman_de.solve_canonical.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

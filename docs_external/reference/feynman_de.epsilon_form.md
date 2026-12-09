# feynman_de.epsilon_form

> `epsilon_form(A, x, eps)`  
> (A′, T) with A′ = gauge_transform(A, T, x) = ε S(x) in d log form: fuchsify, normalize, then the constant ε-factorising gauge.

*Module:* `wolfsymb.feynman_de`

## Details

- The block-triangular reduction of Lee and Fuchsia (for systems whose whole matrix admits no constant ε-factorisation) is not implemented yet.

## Examples

### Basic examples

```python
A = gauge_transform(box, [[x, 0, 0], [1/(x + 1)**2, 1, 0], [0, 1/x**2, 1/(x - 3)]], x)
is_fuchsian(A, x)
```
```text
= False
```

```python
S, T = epsilon_form(A, x, eps)
is_epsilon_form(S, eps), is_fuchsian(S, x)
```
```text
= (True, True)
```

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
- Numerical solution (not yet here): F. Moriello, [arXiv:1907.13234](https://arxiv.org/abs/1907.13234); *DiffExp*,
  M. Hidding, [arXiv:2006.05510](https://arxiv.org/abs/2006.05510); *AMFlow*, X. Liu, Y.-Q. Ma,
  [arXiv:2201.11669](https://arxiv.org/abs/2201.11669); M. Mezzarobba, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967).

## Related functions

[`feynman_de.fuchsify`](feynman_de.fuchsify.md) · [`feynman_de.normalize`](feynman_de.normalize.md) · [`feynman_de.epsilon_factor`](feynman_de.epsilon_factor.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

# feynman_de.epsilon_factor

> `epsilon_factor(A, x, eps)`  
> a constant gauge T(ε) with T^(−1) A T = ε S(x), for a Fuchsian system with normalised eigenvalues; raises when none exists.

*Module:* `wolfsymb.feynman_de`

## Details

- Lee's step: with residues A_k(ε), solve A_k(ε) T = (ε/μ) T A_k(μ) for all k as a linear system over Q(ε) and pick an invertible solution.
- For a system that is not yet Fuchsian or normalised use epsilon_form, which runs the balances first.

## Examples

### Basic examples

```python
A = gauge_transform(box, [[1, eps, 0], [0, 1 + eps, 0], [1, 0, 2]], x)
T = epsilon_factor(A, x, eps)
is_epsilon_form(gauge_transform(A, T, x), eps)
```
```text
= True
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
- Certified numerical transport (implemented here on the Pfaffian kernel of the hypergeometric engine): M. Mezzarobba,
  *Rigorous multiple-precision evaluation of D-finite functions*, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967),
  and *NumGfun*, [arXiv:1002.3077](https://arxiv.org/abs/1002.3077); FLINT/Arb ball arithmetic (F. Johansson).
- Other numerical approaches to Feynman DEs: F. Moriello, [arXiv:1907.13234](https://arxiv.org/abs/1907.13234); *DiffExp*,
  M. Hidding, [arXiv:2006.05510](https://arxiv.org/abs/2006.05510); *AMFlow*, X. Liu, Y.-Q. Ma,
  [arXiv:2201.11669](https://arxiv.org/abs/2201.11669); M. Mezzarobba, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967).

## Related functions

[`feynman_de.gauge_transform`](feynman_de.gauge_transform.md) · [`feynman_de.solve_canonical`](feynman_de.solve_canonical.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

# feynman_de.epsilon_form

> `epsilon_form(A, x, eps)`  
> (A′, T) with A′ = gauge_transform(A, T, x) = ε S(x) in d log form: fuchsify, normalize, then the constant ε-factorising gauge.

*Module:* `wolfsymb.feynman_de`

## Details

- A system that is block-lower-triangular after a permutation (block_triangular) is reduced as in Lee's algorithm and Fuchsia: each diagonal block to ε-form, then each off-diagonal block Fuchsian by I + d/(x − x₀)^p with d + (ε/p)(a₀d − dc₀) + b₀/p = 0, then a constant ε-factorising gauge for the whole matrix.
- Not every system has an ε-form by rational transformations (e.g. elliptic sectors, or ε⁰ couplings that are not removable); an error is raised then.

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
- Certified numerical transport (implemented here on the Pfaffian kernel of the hypergeometric engine): M. Mezzarobba,
  *Rigorous multiple-precision evaluation of D-finite functions*, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967),
  and *NumGfun*, [arXiv:1002.3077](https://arxiv.org/abs/1002.3077); FLINT/Arb ball arithmetic (F. Johansson).
- Other numerical approaches to Feynman DEs: F. Moriello, [arXiv:1907.13234](https://arxiv.org/abs/1907.13234); *DiffExp*,
  M. Hidding, [arXiv:2006.05510](https://arxiv.org/abs/2006.05510); *AMFlow*, X. Liu, Y.-Q. Ma,
  [arXiv:2201.11669](https://arxiv.org/abs/2201.11669); M. Mezzarobba, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967).

## Related functions

[`feynman_de.fuchsify`](feynman_de.fuchsify.md) · [`feynman_de.normalize`](feynman_de.normalize.md) · [`feynman_de.epsilon_factor`](feynman_de.epsilon_factor.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)

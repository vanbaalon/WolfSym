# algint.pseudoelliptic

> `algint.pseudoelliptic(f, x, sample=None)`  
> the pseudo-elliptic decision for ∫ R(x, √P) dx, deg P = 3 or 4: elementary or not, the torsion orders, an antiderivative.

*Module:* `wolfsymb.algint`

## Details

- After the algebraic Hermite reduction the third-kind part's residues are grouped into classes of Q-proportional values; each class gives a divisor D = Σ eᵢ([uᵢ, vᵢ] − [uᵢ, −vᵢ]) in Mumford's form over Q(θ). The integral is elementary iff every D is torsion on the elliptic curve y² = P and the remainder after the logarithms is exact (Abel, Chebyshev, Risch, Trager).
- Torsion: the order of D modulo several good primes (points of a Weierstrass model over F_p, the group law); different orders prove infinite order. With an order n, f = (a + b√P)/∏uᵢ^(n|eᵢ|) with div f = nD is found by linear algebra over Q(θ) (none: not torsion), and the answer is (θ/n) log f, written as a real log or arctangent.
- Returns {"elementary": True | False | None, "orders": [...], "antiderivative": F, "conditions": [...], "special": [...]}; None means not decided (more than one parameter, several residue classes with a parameter, residue fields beyond degree 12, a Q-linear relation between the residues of different classes or among the conjugates of one, detected by PSLQ).
- One parameter t (Euler's (x² − 1)/((x² + 1)√(x⁴ + a x² + 1)), Kubert's torsion families in Tate's normal form): the test runs at 16 rational values of t, θ, the order n and the function a + b y (b monic) are fitted as rational functions of t from the values, and the antiderivative is certified exactly over Q(t) (the remainder after the logarithms must reduce to d(G y)). A divisor of infinite order at two specialisations proves "not elementary for generic t" (specialisation preserves torsion). `conditions`: polynomials in t that must not vanish; `special`: when a first-kind remainder is left for generic t, its numerators: the roots in t are the pseudo-elliptic members (Kubert N = 5: dx/(x y) is elementary exactly at t = 3).
- Residue fields of degree > 2 (up to 12) give a `rootSum` over the roots of the residue polynomial, valid on the interval around the sample where no logarithm crosses its cut.
- `sample`: a value of x (and of the parameters) for the region of the antiderivative; by default the one `integrate` picks.

## Examples

### Basic examples

```python
pseudoelliptic(x/sqrt(x**4 + 10*x**2 - 96*x - 71), x)
```
```text
= {'elementary': True, 'orders': [8], 'antiderivative': log(x^8 + 20 * x^6 - 128 * x^5 + 54 * x^4 - 1408 * x^3 + 3124 * x^2 + (x^6 + 15 * x^4 - 80 * x^3 + 27 * x^2 - 528 * x + 781) * sqrt(x^4 + 10 * x^2 - 96 * x - 71) + 10001) / 8, 'conditions': [], 'special': []}
```

```python
pseudoelliptic((x**2 - 1)/((x**2 + 1)*sqrt(x**4 + 1)), x)
```
```text
= {'elementary': True, 'orders': [1], 'antiderivative': -sqrt(2) * atan(sqrt(2) * x / sqrt(x^4 + 1)) / 2, 'conditions': [], 'special': []}
```

### Scope

```python
pseudoelliptic(1/((x - 2)*sqrt(x**3 + 1)), x)['orders']
```
```text
= [3]
```

```python
pseudoelliptic(x**2/sqrt(x**4 + x + 1), x)['elementary']
```
```text
= False
```

### Options

```python
pseudoelliptic(1/(x*sqrt(x**3 + 1)), x, sample={x: Fraction(1, 2)})
```
```text
= {'elementary': True, 'orders': [3], 'antiderivative': log(-(2 * sqrt(x^3 + 1) - x^3 - 2)) / 3 - log(x), 'conditions': [], 'special': []}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `sample` | dict \| None | `None` | values of x and of the parameters inside the interval wanted |

## Algorithms and credits

- P. L. Chebyshev, "Sur l'intégration des différentielles qui contiennent une racine carrée d'un polynome du
  troisième ou du quatrième degré", J. Math. Pures Appl. 2 (1857) 1-42.
- J. H. Davenport, On the Integration of Algebraic Functions, LNCS 102, Springer 1981; B. M. Trager, PhD thesis,
  MIT 1984; M. Bronstein, Symbolic Integration I, Springer 2005 (the algebraic case).
- Torsion of reductions: J. H. Silverman, The Arithmetic of Elliptic Curves, VII.3.

## Related functions

[`algint.integrate_algebraic`](algint.integrate_algebraic.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)

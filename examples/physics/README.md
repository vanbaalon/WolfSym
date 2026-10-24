# Physics derivations as WolfSymb scripts

Each file is a derivation written in FacetIR syntax: narration, computations and `check(...)` statements
that must hold. Run one or all of them:

    wolfsymb run examples/physics/02_schwarzschild.ws
    wolfsymb run examples/physics/*.ws

| Script | Derivation | Checks |
|---|---|---:|
| `01_einstein_equations.ws` | Einstein's equations from the Einstein-Hilbert action: Jacobi's formula, the Palatini identity (proved in components), the variation in abstract indices, the trace, the contracted Bianchi identity, the Gauss-Bonnet term trivial in four dimensions | 10 |
| `02_schwarzschild.ws` | Schwarzschild from the reduced action (Weyl's method) and from G_ab = 0; Ricci flatness, Kretschmann scalar | 7 |
| `03_reissner_nordstrom.ws` | Charged black hole from the Einstein-Maxwell equations; horizons, Kretschmann scalar | 7 |
| `04_friedmann.ws` | Friedmann equations, energy conservation, rho(a) for p = w rho, matter, radiation and de Sitter expansion, the closed cycloid universe, the deceleration parameter | 13 |
| `05_geodesics.ws` | Schwarzschild geodesics, conserved energy and angular momentum, the orbit equation, perihelion precession (Mercury: 43" per century), light bending 4M/b, the ISCO at r = 6M | 12 |
| `06_hydrogen_schrodinger.ws` | Hydrogen from the Schrödinger equation: separation of variables, asymptotics, the series recurrence and its termination, E_n = -1/(2n^2), Laguerre radial functions, normalisation, <r>, the virial theorem, degeneracy n^2 | 14 |
| `07_hydrogen_so4.ws` | Hydrogen from so(4): L and the Runge-Lenz vector as differential operators, their commutators and constraints, so(4) = su(2) + su(2), Pauli's spectrum and degeneracy | 19 |
| `08_harmonic_oscillator.ws` | Ladder-operator algebra, the position representation (ground state from a first-order ODE, excited states, orthonormality), Hermite polynomials from the series method | 14 |
| `09_angular_momentum.ws` | su(2) from L = r x p, L^2 on the sphere, the associated Legendre equation, Legendre polynomials (series, Rodrigues, orthogonality), spherical harmonics, the abstract Casimir | 22 |
| `10_maxwell.ws` | Maxwell's equations from the action, E and B form, homogeneous equations, gauge invariance, charge conservation, Lorenz gauge, plane waves, Poynting's theorem | 13 |

Units: G = c = 1 (relativity), atomic units hbar = m = e = 1 (hydrogen), hbar = m = omega = 1 (oscillator),
Heaviside-Lorentz with c = 1 (electrodynamics).

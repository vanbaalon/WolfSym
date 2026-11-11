# Physics special functions

Harmonic sums, shifted zeta, Barnes G, Jacobi theta and bounded special-function identities.

## Native scalar functions

- [`harmonic_number`](harmonic_number.md) — H_n or generalized H_n^(r).
- [`hurwitz_zeta`](hurwitz_zeta.md) — Shifted zeta with Mathematica argument order.
- [`barnes_g`](barnes_g.md) — Entire Barnes G, G(1)=1 and G(z+1)=Gamma(z)G(z).
- [`elliptic_theta`](elliptic_theta.md) — Jacobi theta_j(z,q); the two-argument form sets z=0.
- [`stieltjes_gamma`](stieltjes_gamma.md) — Stieltjes constant gamma_n(a): the regular Laurent coefficients of Hurwitz zeta at s=1.

## Explicit reductions

- [`function_expand`](function_expand.md) — Apply bounded, branch-aware special-function identities.
- [`whittaker_w`](whittaker_w.md) — Principal Whittaker W via exp(-z/2)*z^(m+1/2)*U(m-k+1/2,1+2*m,z).
- [`chebyshev_t`](chebyshev_t.md) — Exact Chebyshev polynomial T_n(x).
- [`chebyshev_u`](chebyshev_u.md) — Exact Chebyshev polynomial U_n(x).
- [`gegenbauer_c`](gegenbauer_c.md) — Gegenbauer C_n^lambda(x), or the renormalized two-argument form.

# Numerical ODEs, events and shooting

Reusable dense IVP solutions, explicit precision contracts, events, breakpoints and boundary-value shooting.

## Initial-value systems

- [`ODESystem`](ODESystem.md) — Prepare y'=f(t,y), from symbolic expressions or a numerical callback.
- [`ODEEvent`](ODEEvent.md) — Continuous real scalar zero event for an ODE solution.
- [`solve_ivp`](solve_ivp.md) — Integrate an ODESystem and return reusable dense output with termination metadata.
- [`ndsolve`](ndsolve.md) — Lower higher-order IVP equations and integrate the resulting state system.

## Boundary values

- [`shooting_solve`](shooting_solve.md) — Solve boundary and normalization equations with single or multiple shooting.

# Admissibility and local optimization

Exact real sets, bounded integer witnesses and numerical local minima with separate feasibility and stability evidence.

## Exact constraints

- [`reduce_real`](reduce_real.md) — Return the exact real solution set of a univariate rational-polynomial predicate.
- [`find_instance`](find_instance.md) — Return exact witnesses with explicit exhaustion and budget status.
- [`RealSet`](RealSet.md) — An exact union of ordered disjoint real intervals.
- [`RealInterval`](RealInterval.md) — A closed/open interval or isolated point.
- [`WitnessResult`](WitnessResult.md) — Exact witnesses and explicit search completion evidence.

## Local candidates

- [`find_minimum`](find_minimum.md) — Find a local stationary candidate and independently check feasibility and tangent curvature.
- [`find_maximum`](find_maximum.md) — Find a local maximum candidate with original-objective signs.
- [`multistart_minimum`](multistart_minimum.md) — Run reproducible local searches and return labeled candidates.
- [`classify_extremum`](classify_extremum.md) — Check scaled stationarity, feasibility and constrained Lagrangian curvature.

## Numerical evidence

- [`MinimumResult`](MinimumResult.md) — A local numerical candidate and independent diagnostics.
- [`MaximumResult`](MaximumResult.md) — Local maximum candidate with signed stability evidence.
- [`MultistartResult`](MultistartResult.md) — A reproducible collection of local search results.
- [`StabilityResult`](StabilityResult.md) — Separate numerical feasibility, KKT and tangent curvature evidence.

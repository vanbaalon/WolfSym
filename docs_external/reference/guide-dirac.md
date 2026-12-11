# Dirac traces in D dimensions

`gamma_trace` (script `gammaTrace`) computes tr(γ^{s1} … γ^{sn}) in dimensional regularisation: every slot is a
Lorentz index or a slashed momentum, indices in two slots are summed over in D dimensions, and the result is a
polynomial in D and `Pair(a, b)` (FeynCalc's Pair: the metric, p^a, or p·q). The kernel (C++) enumerates the
(2n − 1)!! pairings and contracts each through chains of repeated indices: 16 free indices give 2,027,025 terms in
3.9 s; a fully contracted trace of 16 γ takes 0.12 s.

γ5 needs a scheme: without one the call raises E_CONVENTION_REQUIRED with the choices NDR, BMHV and Larin. NDR
(anticommuting γ5) is supported for γ5 with at most four other γ; with γ5 = i γ^0 γ^1 γ^2 γ^3,
tr(γ^a γ^b γ^c γ^d γ5) = −4 i eps(a, b, c, d) with eps^{0123} = +1. Traces with γ5 and six or more other γ are
ambiguous in NDR and are refused; BMHV and Larin are not implemented yet.

Checks (tests/golden/test_flagship_f2.py): the number of pairings, the D-dimensional contraction identities, and
agreement at D = 4 with explicit 4×4 Dirac matrices for random momenta, contracted indices and the γ5 convention.

## Traces

- [`dirac.gamma_trace`](dirac.gamma_trace.md) — tr(γ^{s1} … γ^{sn}) in D dimensions; slots are index names, momentum names (listed in momenta) or "5".
- [`gammaTrace`](gammaTrace.md) — the trace of Dirac matrices in a script.

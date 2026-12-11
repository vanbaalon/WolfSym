"""Reference sources: traces of Dirac matrices in D dimensions (wolfsymb.dirac; flagship F2 of PLAN-V4 §2.6)."""

from build_reference import entry

G = ["dirac"]

GUIDE = dict(
    name="dirac",
    title="Dirac traces in D dimensions",
    summary="""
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
""",
    sections=[("Traces", ["dirac.gamma_trace", "gammaTrace"])],
)

ENTRIES = [
    entry("dirac.gamma_trace",
          [("gamma_trace(slots, momenta=(), D=symbol('D'), trace_norm=4, gamma5_scheme=None)",
            "tr(γ^{s1} … γ^{sn}) in D dimensions; slots are index names, momentum names (listed in momenta) or \"5\".")],
          module="wolfsymb.dirac", setup="from wolfsymb.dirac import gamma_trace",
          details=["`Pair(a, b)`: the metric g^{ab} for two indices, p^a for a momentum and an index, p·q for two momenta; "
                   "arguments in canonical order. An odd number of γ gives 0; `trace_norm` is tr(1).",
                   "An index in more than two slots is an error. D may be a number (`D=4`).",
                   "γ5: `gamma5_scheme='NDR'` for traces with γ5 and at most four other γ (see the guide for the ε "
                   "convention); otherwise E_CONVENTION_REQUIRED (no scheme) or E_UNSUPPORTED_DOMAIN."],
          examples={"Basic examples": ["gamma_trace(['mu', 'nu'])",
                                       "gamma_trace(['mu', 'a', 'mu', 'b'])",
                                       "gamma_trace(['p', 'q', 'p', 'q'], momenta=['p', 'q'])",
                                       "gamma_trace(['a', 'b', 'c', 'd', '5'], gamma5_scheme='NDR')"],
                    "Scope": ["gamma_trace(['mu', 'nu', 'rho', 'mu', 'nu', 'rho'])",
                              "gamma_trace(['mu', 'mu'], D=4)"]},
          errors={"E_CONVENTION_REQUIRED": "γ5 without gamma5_scheme", "E_UNSUPPORTED_DOMAIN": "an unsupported γ5 case"},
          related=["gammaTrace"], guides=G),
    entry("gammaTrace", [("gammaTrace(slots, \"Momenta\" -> list(...), \"Dimension\" -> D, \"Gamma5Scheme\" -> \"NDR\")",
                          "the trace of Dirac matrices in a script.")],
          module="wolfsymb.script", details=["The options are those of `dirac.gamma_trace`; also \"TraceNormalization\"."],
          examples={"Basic examples": ['%ws\ngammaTrace(list("mu", "p", "mu", "q"), "Momenta" -> list("p", "q"))']},
          related=["dirac.gamma_trace"], guides=G),
]

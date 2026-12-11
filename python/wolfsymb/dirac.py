"""Traces of Dirac matrices in D dimensions (flagship F2 of PLAN-V4 §2.6; the C++ kernel is cpp/dirac/trace.cpp).

    gamma_trace(["mu", "nu", "mu", "rho"])                 4*(2 - D)*Pair(nu, rho)
    gamma_trace(["p", "q", "p", "q"], momenta=["p", "q"])   8*Pair(p, q)^2 - 4*Pair(p, p)*Pair(q, q)
    gamma_trace(["a", "b", "c", "d", "5"], gamma5_scheme="NDR")   -4*I*eps(a, b, c, d)

A slot is a Lorentz index, a slashed momentum (a name listed in ``momenta``) or "5" (γ5). Pairings are written
Pair(a, b) (FeynCalc's Pair): the metric for two indices, p^a for a momentum and an index, p·q for two momenta. An index in two slots
is summed over in D dimensions. The trace of the unit matrix is ``trace_norm`` (4).

γ5 has no consistent D-dimensional definition, so a trace containing it needs ``gamma5_scheme``: without one the
call raises E_CONVENTION_REQUIRED with the choices. "NDR" (anticommuting γ5) is supported for γ5 with at most four
other γ: γ5 is moved to the end (a sign per γ passed), γ5² = 1, and tr(γ^a γ^b γ^c γ^d γ5) = −4 i eps(a, b, c, d)
(times trace_norm / 4). With γ5 = i γ^0 γ^1 γ^2 γ^3 this fixes eps^{0123} = +1 (tr(γ^0 γ^1 γ^2 γ^3 γ5) = −4 i, checked
with explicit matrices in tests/golden/test_flagship_f2.py); with the opposite sign of eps (eps^{0123} = −1) the same
trace reads +4 i eps. Traces with γ5 and
six or more other γ are scheme-ambiguous in NDR and are refused; "BMHV" and "Larin" are not implemented yet.
"""

from __future__ import annotations

from . import _core, api
from .errors import ConventionRequiredError, UnsupportedDomainError

__all__ = ["gamma_trace", "SCRIPT_FUNCTIONS"]

_SCHEMES = [
    {"value": "NDR", "note": "anticommuting γ5; traces with γ5 and four or more other γ are ambiguous in D dimensions"},
    {"value": "BMHV", "note": "algebraically consistent; splits the D-dimensional Lorentz structure (not implemented yet)"},
    {"value": "Larin", "note": "practical prescription for axial currents (not implemented yet)"},
]
_G5 = {"5", "g5", "gamma5", "γ5"}


def _as_label(x):
    if isinstance(x, api.Expr):
        if x.kind != "symbol":
            raise UnsupportedDomainError(f"gamma_trace: a slot must be an index or momentum name, not {x}")
        return x.name
    return str(x)


def gamma_trace(slots, momenta=(), D=None, trace_norm=4, gamma5_scheme=None):
    """tr(γ^{s1} ... γ^{sn}) in D dimensions; see the module docstring."""
    names = [_as_label(s) for s in slots]
    moms = {_as_label(m) for m in momenta}
    D = api.symbol("D") if D is None else (D if isinstance(D, api.Expr) else api.number(D))
    norm = api.number(trace_norm) if not isinstance(trace_norm, api.Expr) else trace_norm
    sign = 1
    if any(n in _G5 for n in names):
        if gamma5_scheme is None:
            raise ConventionRequiredError(
                "gamma_trace: a trace with γ5 needs a scheme (gamma5_scheme=...)", hint="gamma5_scheme='NDR'",
                data={"key": "gamma5_scheme", "choices": _SCHEMES})
        if str(gamma5_scheme).upper() != "NDR":
            raise UnsupportedDomainError(f"gamma_trace: the {gamma5_scheme} scheme is not implemented yet; use 'NDR' "
                                         f"for traces with γ5 and at most four other γ")
        # NDR: anticommute every γ5 to the right end, then γ5^2 = 1
        rest, g5 = [], 0
        for i, n in enumerate(names):
            if n in _G5:
                passed = sum(1 for m in names[i + 1:] if m not in _G5)
                sign *= -1 if passed % 2 else 1
                g5 += 1
            else:
                rest.append(n)
        names = rest
        if g5 % 2:
            if len(names) % 2 or len(names) < 4:
                return api.number(0)
            if len(names) > 4:
                raise UnsupportedDomainError(
                    "gamma_trace: in NDR a trace with γ5 and more than four other γ is scheme-ambiguous in D "
                    "dimensions; it needs BMHV (not implemented yet)")
            if len(set(names)) < 4:      # ε with a repeated argument
                return api.number(0)
            eps = api.function("eps", 4)(*[api.symbol(n) for n in names])
            return api.expand(api.number(-sign) * api.I * norm * eps)   # −4 i ε for tr(1) = 4
    labels = [api.symbol(n) for n in names]
    r, _ = _core.gamma_trace(labels, [n in moms for n in names], D, norm)
    return r if sign == 1 else api.expand(-r)


def _script_gamma_trace(slots, *opts):
    """gammaTrace(list(mu, nu, p, ...), "Momenta" -> list(p, q), "Dimension" -> D, "Gamma5Scheme" -> "NDR")."""
    from .script import Rule
    kw = {}
    for o in opts:
        if not isinstance(o, Rule):
            raise UnsupportedDomainError("gammaTrace(slots, \"Momenta\" -> {...}, \"Dimension\" -> D, ...)")
        key = o[0] if isinstance(o[0], str) else str(o[0])
        val = o[1]
        if key == "Momenta":
            kw["momenta"] = list(val) if isinstance(val, list) else [val]
        elif key == "Dimension":
            kw["D"] = val
        elif key == "Gamma5Scheme":
            kw["gamma5_scheme"] = val if isinstance(val, str) else str(val)
        elif key == "TraceNormalization":
            kw["trace_norm"] = val
        else:
            raise UnsupportedDomainError(f"gammaTrace: unknown option {key}")
    return gamma_trace(slots if isinstance(slots, list) else [slots], **kw)


SCRIPT_FUNCTIONS = {"gammaTrace": _script_gamma_trace}

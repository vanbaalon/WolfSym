// Traces of Dirac matrices in D dimensions (flagship F2, PLAN-V4 §2.6; open-items plan track B).
//
// tr(γ^{s1} ... γ^{s2n}) = tr(1) Σ over the (2n−1)!! perfect matchings of the slots of sign × Π pair(s_i, s_j), from
// {γ^a, γ^b} = 2 g^{ab}. A slot is a Lorentz index (a symbol) or a slashed momentum p̸ = p_μ γ^μ. A pairing of two slots
// is Pair(a, b) for two indices (the metric), Pair(p, a) for a momentum and an index (p^a), Pair(p, q) for two momenta
// (p·q); FeynCalc's Pair. An index that occurs in two slots is summed over in D dimensions: each matching is contracted by following
// chains of pairings through the repeated indices; a closed chain gives D (g^a_a). The matchings are enumerated and
// contracted one by one and merged in a hash table, so 2n = 16 slots (2,027,025 matchings) stay in memory.
// γ5 is not handled here (the Python wrapper asks for a scheme; NDR with at most four other γ is reduced there).
#pragma once

#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::dirac {

struct Slot {
    Expr label;          // a symbol: the index, or the momentum's name
    bool momentum = false;
};

// The trace, with tr(1) = trace_norm, in dimension D (a symbol or a number). Odd numbers of slots give 0. The result
// is a polynomial in D and the Pair(.,.) calls (head "Pair", symmetric arguments in canonical order).
Expr gamma_trace(Context* ctx, const std::vector<Slot>& slots, const Expr& D, const Num& trace_norm);

// Number of matchings enumerated by the last call on this thread (for tests and benchmarks).
size_t last_matchings();

}  // namespace wolfsymb::dirac

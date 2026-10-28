// A conservative probe for the exact-value stages in front of the kernel search (core plan §9j, wave 10, W10-7).
//
// api._simplify_search first runs specialvalues.special_values and trig.exact_values over the input. Both only
// rewrite a node when a rule matches it, and the circular rules need an argument that is a rational multiple of pi
// (trig._pi_fraction: None for a symbol, and for any argument without pi that does not expand to 0). The probe answers
// "can the stage change this expression" from one traversal: false only when no node can match, so the caller may skip
// the Python walk (which then returns its input unchanged; a node that does not rebuild to itself counts as a change) without changing any result.
#pragma once

#include <utility>

#include "expr/expr.hpp"
#include "simplify/profile.hpp"

namespace wolfsymb::simp {

// (special_values may change e, exact_values may change e). `sv_heads`: the call heads with registered values
// (specialvalues.call_heads()). A call of a head outside {sin, cos, tan, sec, csc, cot} counts as a possible match
// for the stage whose head set contains it; a circular call counts unless its single argument is a nonzero polynomial
// term or sum of distinct such terms in symbols (no pi, no calls, no products of sums), which can never be a multiple
// of pi.
std::pair<bool, bool> values_possible(const Expr& e, const HeadSet* sv_heads);

}  // namespace wolfsymb::simp

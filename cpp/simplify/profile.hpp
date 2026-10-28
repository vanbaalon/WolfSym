// Per-node profile of an expression: the function head names occurring in it and structural flags (port of
// simprules.profile, core plan §9j, W10-1).
//
// The stages of simplify ask "does e contain one of these heads / a power of a power / a fractional power ..." many
// times about the same nodes; profile(e) answers them all from one traversal, memoised per node for one top-level
// call (clear_call_caches). Nodes are visited through the argument view of Python's Expr.args (tools::args_view: a
// sum's terms with their coefficients, a product's coefficient and factors), as the reference does. An expression
// with a reserved kind (ordered or super product) has no profile (nullopt); the callers then keep their own
// traversal, as in the reference.
#pragma once

#include <cstdint>
#include <initializer_list>
#include <optional>
#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::simp {

// Function head names as small integers (one table per process).
uint32_t name_id(const std::string& name);
const std::string& name_of(uint32_t id);

// A set of head names, interned: equal sets are the same object (so a pointer is a cache key).
struct HeadSet {
    std::vector<uint32_t> ids;  // sorted, distinct
    bool contains(uint32_t id) const;
    bool empty() const { return ids.empty(); }
    bool disjoint(const HeadSet& o) const;
    bool subset_of(const HeadSet& o) const;
};
const HeadSet* intern_heads(std::vector<uint32_t> ids);  // sorts and dedups
const HeadSet* heads_of_names(std::initializer_list<const char*> names);
const HeadSet* heads_of_names(const std::vector<std::string>& names);
const HeadSet* empty_heads();
const HeadSet* union_heads(const HeadSet* a, const HeadSet* b);

enum : uint32_t {
    F_POW_BASE_POW = 1,      // a power whose base is a power
    F_POW_BASE_NEG1 = 2,     // (-1)^...
    F_HALF_OF_SUM = 4,       // (sum or product)^(1/2)
    F_HALF_OF_POW = 8,       // (power)^(1/2)
    F_FRAC_EXP = 16,         // a power with a real non-integer numeric exponent
    F_NONINT_EXP = 32,       // a power whose exponent is not an integer number (symbolic or fractional)
    F_CPLX_EXP = 64,         // a power with a non-real numeric exponent
    F_POW_BASE_MUL = 128,    // (product)^...
    F_MUL_TWO_POWS = 256,    // a product with at least two power factors
    F_MUL_HALF_POW = 512,    // a product with a power factor of exponent denominator 2
    F_PI = 1024,             // the constant pi
};

struct Profile {
    const HeadSet* heads = nullptr;
    uint32_t flags = 0;
};

std::optional<Profile> profile(const Expr& e);
// heads(e): the profile's head set, nullptr when there is no profile.
const HeadSet* heads(const Expr& e);
// has_heads(e, names): through the profile, else a traversal (api._has_heads).
bool has_heads(const Expr& e, const HeadSet* names);
// _heads_of(e): the profile's heads, else every call head of e (_calls_of).
const HeadSet* heads_of(const Expr& e);
// api._has_heads(e, names): a call with one of these names among the argument-view nodes of e.
bool has_heads_traversal(const Expr& e, const HeadSet* names);

// The memoised argument view (Python's Expr.args) of a node, per top-level call.
const std::vector<Expr>& args(const Expr& e);

// Forget the per-call memos of this thread (simplifyext.top_call: a new top-level call is timed cold). Only at a
// point where no stage of this thread is running (references into the memos are held during a stage).
void clear_call_caches();

// Marks a stage in progress on this thread (the entry points of the bindings): the outermost one bounds the memos
// (they are emptied when large at its start; a nested entry never empties them).
struct StageScope {
    StageScope();
    ~StageScope();
    StageScope(const StageScope&) = delete;
    StageScope& operator=(const StageScope&) = delete;
};

// Small helpers shared by the stages.
bool is_pi(const Expr& e);
// Fraction(e.to_python()) for a real number node; nullopt for a non-number or a non-real number.
std::optional<Num> real_number(const Expr& e);
bool is_half(const Num& q);
// The name of a call node (Python's x.name / x.head.name), "" for anything else.
const std::string& call_name(const Expr& e);
uint32_t call_name_id(const Expr& e);  // UINT32_MAX for a non-call

}  // namespace wolfsymb::simp

// Rules of the reserved variadic heads (audit A5), registered by their domain modules: the
// expression core asks the registry instead of naming eta, mzv, hpl or mpl and including the
// modules that implement them.
#pragma once

#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

struct HeadTraits {
    // L0 rule for a call with these arguments; an empty Expr when no rule applies.
    Expr (*l0)(Context* ctx, const Head* head, const std::vector<Expr>& args) = nullptr;
    // Partial derivative with respect to argument k (throws for constant indices).
    Expr (*partial)(const CallNode& c, size_t k, Context* ctx) = nullptr;
};

void register_head_traits(Special s, const HeadTraits& t);
// nullptr when no rules are registered for s.
const HeadTraits* head_traits(Special s);

// Defined by the module layer (cpp/modules.cpp): registers every module's head rules.
// head_traits() calls it once, so registration never depends on static initialisation order
// or on the linker keeping an otherwise unreferenced object file.
void register_builtin_head_traits();

}  // namespace wolfsymb

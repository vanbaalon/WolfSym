// The kernel operations as the Python API calls them (wolfsymb.api.expand / together / cancel / factor without a
// budget): over F_p for a context of characteristic p, else over Q(i). The pipeline uses these so that every step is
// the one the Python reference takes.
#pragma once

#include "expr/expr.hpp"
#include "poly/modular.hpp"
#include "poly/poly.hpp"

namespace wolfsymb::simp {

inline Expr api_expand(const Expr& e) {
    const long p = e.ctx()->settings().characteristic;
    if (p) return expand_mod(e, (uint64_t)p);
    Budget b;
    b.max_terms = -1;
    return expand(e, b);
}

// api.together and api.cancel (both return the canonical rational form through together)
inline Expr api_together(const Expr& e) {
    const long p = e.ctx()->settings().characteristic;
    if (p) return together_mod(e, (uint64_t)p);
    return together(e);
}

inline Expr api_factor(const Expr& e) {
    const long p = e.ctx()->settings().characteristic;
    if (p) return factor_mod(e, (uint64_t)p);
    return factor(e, false);
}

}  // namespace wolfsymb::simp

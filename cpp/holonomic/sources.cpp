#include "holonomic/sources.hpp"

#include "numeric/eval.hpp"

namespace wolfsymb::holo {

Source expr_source(const Expr& e) {
    return [e](acb_t out, slong prec) { evaluate_acb_at(e, out, prec); };
}

}  // namespace wolfsymb::holo

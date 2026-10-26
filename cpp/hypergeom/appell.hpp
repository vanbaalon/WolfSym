// The Appell heads (hypergeometric engine, docs/hypergeom-contract.md): appellF1(a, b1, b2, c, x, y),
// appellF2(a, b1, b2, c1, c2, x, y), appellF3(a1, a2, b1, b2, c, x, y), appellF4(a, b, c1, c2, x, y), with
// Mathematica's names (AppellF1..AppellF4) and argument order. L0 folds the trivial values, d/dx and d/dy are the
// Appell derivative formulas (DLMF 16.13 / contiguity), parameters give derivative heads. Values: inside the
// region of the certified tail bound the double series is summed in C++ (holonomic/pfaffian.hpp, horn_sum);
// elsewhere a numeric hook installed by the Python package (wolfsymb.hypergeom.appell: Pfaffian transport of HG5
// along the radial path, the principal sheet) is called; without the hook NoCertifiedMethod.
#pragma once

#include <flint/acb.h>

#include <functional>
#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::hypergeom {

// 1..4 for appellF1..appellF4, 0 for any other head (derivative heads included).
int appell_kind(const Head* h);
inline bool is_appell_head(const Head* h) { return appell_kind(h) != 0; }

// L0 (build.cpp): x = y = 0 -> 1, a vanishing upper parameter that kills every term but the first -> 1.
Expr appell_l0(Context* ctx, const Head* head, const std::vector<Expr>& args);

// d/d(argument k) (ops.cpp): a closed form for x and y; an empty Expr for a parameter (a derivative head).
Expr appell_partial(const CallNode& c, size_t k, Context* ctx);

// True when the double series with its certified tail bound applies comfortably on the current balls.
bool appell_in_series_region(const CallNode& c, const std::function<const acb_struct*(const Expr&)>& at);

// The principal value as a ball (numeric/eval.cpp).
void appell_evaluate(acb_t res, const CallNode& c, const std::function<const acb_struct*(const Expr&)>& at,
                     slong prec);

// The numeric hook: (kind, exact arguments, digits) -> ball_dump of the value. Installed by the Python bindings;
// it may throw wolfsymb::Error subclasses (BranchRequired, NoCertifiedMethod, ParameterPole, ...).
using AppellHook = std::function<std::string(int kind, const std::vector<Expr>& args, long digits)>;
void set_appell_hook(AppellHook hook);
bool has_appell_hook();

}  // namespace wolfsymb::hypergeom

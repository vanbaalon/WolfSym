// The hypergeometric heads (HG-01, docs/hypergeom-contract.md): 0F1, 1F1, U, 2F1, their regularized forms
// and the reserved variadic hypergeometricPFQ(p, q, a1..ap, b1..bq, z). One description of a call
// (upper and lower parameters, argument, regularized flag) serves L0, derivatives, series and numerics.
#pragma once

#include <flint/acb.h>

#include <functional>
#include <optional>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::hypergeom {

struct HyperCall {
    std::vector<Expr> upper, lower;
    Expr z;
    bool regularized = false;
    bool tricomi = false;  // HypergeometricU(a, b, z): upper = {a}, lower = {b}
};

// The description of a (non-derivative) hypergeometric call; nullopt for any other node.
std::optional<HyperCall> describe(const Expr& e);
std::optional<HyperCall> describe(const CallNode& c);
bool is_hyper_head(const Head* h);

// The canonical call for (upper; lower; z): the fixed heads for (p, q) in {(0,1), (1,1), (2,1)}, else
// hypergeometricPFQ[Regularized] with the variadic layout. L0 applies.
Expr make_pfq(Context* ctx, const std::vector<Expr>& upper, const std::vector<Expr>& lower, const Expr& z,
              bool regularized);

// L0 of a fixed-arity head (called from build.cpp); an empty Expr when no rule applies.
Expr fixed_l0(Context* ctx, const Head* head, const std::vector<Expr>& args);

// d/dz of a hypergeometric call (z the last argument).
Expr z_derivative(const CallNode& c, Context* ctx);

// The Taylor coefficient of z^k at z = 0 (parameters constant); throws ParameterPole at a genuine
// lower-parameter pole of the ordinary function. U has no Taylor series at 0 (a branch point).
Expr taylor_coefficient(Context* ctx, const HyperCall& h, long k);

// The principal value as a ball (numeric/eval.cpp); `at` gives the balls of the arguments.
void evaluate(acb_t res, const CallNode& c, const std::function<const acb_struct*(const Expr&)>& at, slong prec);

// The cut in z: 0 none (entire in z), 1 the ray (1, inf) (q+1Fq), 2 the ray (-inf, 0] (U), 3 unknown.
int cut_kind(const HyperCall& h);

}  // namespace wolfsymb::hypergeom

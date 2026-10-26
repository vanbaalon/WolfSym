// Parameter derivatives of the hypergeometric functions (HG4, docs/hypergeom-contract.md decisions log).
//
// Representation: the reserved variadic head
//     hypergeometricPFQDerivative(p, q, m1..mp, n1..nq, a1..ap, b1..bq, z)
//       = d^m1/da1^m1 ... d^nq/dbq^nq  pFq(a1..ap; b1..bq; z)
// (the derivative orders first, then the layout of hypergeometricPFQ; z-derivatives are folded exactly into
// shifted parameters, so the head has no z order). Mathematica: Derivative[{m..}, {n..}, 0][HypergeometricPFQ]
// [{a..}, {b..}, z]. For (p, q) in {(0,1), (1,1), (2,1)} it normalises to the derivative heads of the fixed
// heads (Derivative[m1, m2, n1, 0][hypergeometric2F1], ...), with all orders zero to the function itself.
//
// Numerics: d^alpha F by polarization, sum_v (-1)^(K-|v|) prod binom(alpha_i, v_i) [t^K] F(x + v t), each
// [t^K] a power series in t summed by Arb's acb_hypgeom_pfq_series_direct with its rigorous tail bound: certified
// for p <= q (any z) and p = q + 1 inside |z| < 1; elsewhere NoCertifiedMethod (Python:
// hypergeom/epsilon.py pfq_parameter_derivative continues by path transport).
#pragma once

#include <flint/acb.h>

#include <functional>
#include <optional>
#include <string>
#include <vector>

#include "expr/expr.hpp"
#include "holonomic/holonomic.hpp"
#include "hypergeom/heads.hpp"

namespace wolfsymb::hypergeom {

// A parameter-derivative call: the function, orders per upper and lower parameter and in z (z only for the
// derivative heads of the fixed heads, whose orders include z).
struct DerivativeCall {
    HyperCall h;
    std::vector<int> mu, nu;
    int nz = 0;
};

bool is_pfq_derivative_head(const Head* h);
// hypergeometricPFQDerivative nodes and derivative heads of the hypergeometric heads (not U); nullopt otherwise.
std::optional<DerivativeCall> describe_derivative(const CallNode& c);

// The canonical derivative call (fixed-head derivative heads where they exist; the function when all orders
// are zero). Only the ordinary (non-regularized) function.
Expr make_pfq_derivative(Context* ctx, const std::vector<Expr>& upper, const std::vector<Expr>& lower, const Expr& z,
                         const std::vector<int>& mu, const std::vector<int>& nu);

// d/d(argument k) of a hypergeometricPFQ / hypergeometricPFQRegularized call in a parameter slot.
Expr pfq_parameter_partial(const CallNode& c, size_t k, Context* ctx);

// Certified value of a derivative call (see the header comment).
void evaluate_derivative(acb_t res, const CallNode& c, const std::function<const acb_struct*(const Expr&)>& at,
                         slong prec);

// Taylor coefficients in t of F(a0 + alpha t; b0 + beta t; z0 + gamma t) (Laurent when a lower parameter sits at a
// pole of the ordinary function, lower_poles[j] = m >= 0 when b0_j = -m exactly and beta_j != 0: valuation < 0), coefficients t^valuation .. t^(valuation + len - 1), as exact ball
// dumps, certified to `digits` relative to the largest coefficient. regularized: the regularized function.
// nterms: the number of series terms (an exactly terminating series), or -1 (chosen by Arb with a tail bound).
std::vector<std::string> parameter_series(const std::vector<holo::Source>& a0, const std::vector<holo::Source>& alpha,
                                          const std::vector<holo::Source>& b0, const std::vector<holo::Source>& beta,
                                          const holo::Source& z0, const holo::Source& gz,
                                          const std::vector<long>& lower_poles, long nterms, long len, long digits,
                                          bool regularized, long& valuation);

void register_pfq_derivative_traits();

}  // namespace wolfsymb::hypergeom

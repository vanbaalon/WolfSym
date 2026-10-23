// Kernel entry point: evaluate text that contains operations.
//
// parse() only reads expressions. run() also evaluates the operation heads of
// the kernel vocabulary, written in FacetIR or in Mathematica syntax:
//
//   FacetIR                                      Mathematica
//   expand(e), together(e), cancel(e), factor(e)  Expand[e], Together[e], ...
//   series[x -> a](f) @ need(order(n))           Series[f, {x, a, n}]
//   lim[x -> a](f) @ from(above|below|both)      Limit[f, x -> a, Direction -> ...]
//   normal(S)                                    Normal[S]
//   seriesCoefficient(f, x, a, n)                SeriesCoefficient[f, {x, a, n}]
//   N(e) @ need(digits(d))                       N[e, d]
//
// The point inf is x -> +infinity (Infinity in Mathematica).
#pragma once

#include <string>

#include "io/lower.hpp"
#include "numeric/eval.hpp"
#include "series/series.hpp"

namespace wolfsymb {

struct RunResult {
    enum class Kind { Expression, Series, Limit, Numeric } kind = Kind::Expression;
    Expr expr;
    SeriesResult series;
    LimitResult limit;
    BallResult numeric;
};

RunResult run_text(const std::string& text, const std::string& dialect, const ReadOptions& opts);
RunResult run_facet(const facet::Ref& tree, const ReadOptions& opts);

}  // namespace wolfsymb

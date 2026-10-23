// Mapping between FacetIR trees and WolfSymb expressions, plus the
// Mathematica InputForm/FullForm bridge (V1 §5.9).
#pragma once

#include <functional>
#include <map>
#include <string>

#include "expr/expr.hpp"
#include "io/facet.hpp"

namespace wolfsymb {

struct ReadOptions {
    Context* ctx = nullptr;
    const std::map<std::string, Expr>* symbols = nullptr;  // names resolved first
    bool strict = false;  // unknown symbols and functions are errors instead of new declarations
    // Evaluates operation heads (expand, series, lim, ...) met inside an
    // expression; without it they are rejected. Set by the kernel entry point.
    std::function<Expr(const facet::Node&)> operation;
};

// FacetIR tree -> expression. Reading applies L0 only, except that
// diff[x](...) is evaluated, because a derivative of a general expression has
// no unevaluated form in the kernel.
Expr from_facet(const facet::Ref& tree, const ReadOptions& opts);

// Expression -> FacetIR tree. `pretty` uses subtraction, division, sqrt and
// diff sugar (for Surface and LaTeX); otherwise the tree mirrors the canonical
// structure with n-ary + and * (for Core, Strict and Object).
facet::Ref to_facet(const Expr& e, bool pretty);

// Text in a named projection: the FacetIR projections "surface", "strict",
// "core", "object" (and "latex", write-only), or Mathematica "mathematica"
// (InputForm) and "fullform".
Expr parse_text(const std::string& text, const std::string& projection, const ReadOptions& opts);
std::string print_text(const Expr& e, const std::string& projection);
std::string print_latex(const Expr& e);

// Mathematica bridge: InputForm (default) or FullForm.
std::string to_mathematica(const Expr& e, bool full_form = false);
Expr from_mathematica(const std::string& text, const ReadOptions& opts);
// Mathematica text as a FacetIR tree (operations such as Series[...] become
// their FacetIR heads; see io/kernel.hpp).
facet::Ref read_mathematica_tree(const std::string& text);

}  // namespace wolfsymb

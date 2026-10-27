// Kernel tools for search, learning and data generation (requested by the
// neural simplifier module, wolf_neural_module/docs/UPSTREAM_REQUESTS.md).
//
// Everything here is exact and deterministic and goes through the L0
// builders; nothing changes kernel semantics.
#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

// ---------------------------------------------------------------- structure

// The SymPy-like argument view used by Python's Expr.args: a sum lists its
// constant (if nonzero) and its terms with their coefficients; a product its
// coefficient (if not 1) and its factors; powers and calls their operands.
std::vector<Expr> args_view(const Expr& e);
// Rebuild a node of the same kind from a (modified) argument view.
Expr from_args(const Expr& like, const std::vector<Expr>& args);

// Subexpression at a path of argument indices (empty path: e itself).
Expr subexpr_at(const Expr& e, const std::vector<int>& path);
// e with the subexpression at `path` replaced by `value` (only that
// occurrence; the spine above it is rebuilt through L0).
Expr replace_at(const Expr& e, const std::vector<int>& path, const Expr& value);

// Statistics from one traversal of the DAG; never renders the expression.
struct Stats {
    size_t unique_nodes = 0;
    double tree_size = 0;      // nodes counted with multiplicity (saturating double)
    size_t depth = 0;
    size_t term_count = 0;     // top-level terms (1 if not a sum)
    long leaf_count = 0;       // Mathematica's LeafCount of the expression
    bool rational_in_symbols = false;  // rational function of symbols only
    bool polynomial = false;           // ... and no negative powers
    bool gaussian = false;             // contains a non-real number
    long max_coefficient_bits = 0;     // largest numerator/denominator size
    size_t symbols = 0;
    size_t calls = 0;
};
Stats stats(const Expr& e);

// Mathematica's LeafCount, counted on the expression's Mathematica form:
// heads count as leaves, Rational[p, q] and Complex[a, b] are decomposed,
// exp(x) is Power[E, x], Derivative[n][f][x] has the compound head.
long leaf_count(const Expr& e);
// The same count with a caller-owned cache of per-node counts (hash-consed nodes, so one cache serves every
// expression that shares subtrees, e.g. all states of one simplify search).
long leaf_count_cached(const Expr& e, ExprMap<long>& cache);

// Stable digest: SHA-256 (hex) of "wolfsymb-digest-v1" followed by the
// schema-1 CBOR serialisation, which covers the structure, exact numbers,
// symbol names and assumptions, function heads and the context settings.
// Equal L0 forms in equal contexts have equal digests on every platform.
std::string digest(const Expr& e);

// Polynomial data in one call. The expression must be a polynomial in
// `vars` (all free symbols when empty) with coefficients free of them; it is
// expanded first (returned unchanged if already expanded).
struct PolyInfo {
    std::vector<Expr> vars;
    std::vector<long> degrees;     // degree in each variable
    long total_degree = 0;
    size_t term_count = 0;         // terms of the expanded polynomial
    long coefficient_bits = 0;     // height: largest numerator/denominator size of the numeric coefficients
    Num content;                   // rational content of the numeric coefficients (positive)
    bool numeric_coefficients = true;  // coefficients are numbers (no parameters)
};
PolyInfo poly_info(const Expr& e, const std::vector<Expr>& vars);

// ---------------------------------------------------------------- transformations

Expr numerator(const Expr& e);    // of the canonical rational form, integer coefficients
Expr denominator(const Expr& e);

// Pull out the rational content and the common monomial factor of a sum:
// 6x^2 + 4x -> 2*x*(3x + 2). Products are treated factor by factor.
Expr factor_terms(const Expr& e);

// Collect in the given variables (nested in their order), like Mathematica's
// Collect[e, {v1, v2, ...}]. `coeff_op` is applied to each coefficient:
// "" (none), "together", "cancel", "factor", "expand", "factor_terms".
Expr collect(const Expr& e, const std::vector<Expr>& vars, const std::string& coeff_op = "");
// collect(e, vars, coeff_op) given expanded = expand(e) (which collect computes first).
Expr collect_expanded(const Expr& e, const Expr& expanded, const std::vector<Expr>& vars, const std::string& coeff_op = "");

// Partial fractions in `var` over Q (other symbols are coefficients), like
// Mathematica's Apart[e, var]: polynomial part plus a_j(var) / q(var)^k with
// deg a_j < deg q for the irreducible factors q of the denominator.
Expr apart(const Expr& e, const Expr& var);

// Apply `op` to the sum of the selected arguments of a sum (indices into
// args_view(e)) and rebuild the sum: the "combine a chosen subset of terms"
// move. op: "together", "cancel", "factor", "expand", "factor_terms",
// "apart" (needs var), "collect" (needs var).
Expr merge_terms(const Expr& e, const std::vector<int>& indices, const std::string& op,
                 const Expr& var = Expr());

// Apply a named operation to e: "expand", "together", "cancel", "factor",
// "factor_terms", "apart", "collect", "numerator", "denominator".
Expr apply_op(const Expr& e, const std::string& op, const Expr& var = Expr());

// Form predicates (each compares with the canonical result of its operation).
bool is_expanded(const Expr& e);
bool is_together(const Expr& e);
bool is_factored(const Expr& e);
bool is_collected(const Expr& e, const std::vector<Expr>& vars);
bool is_apart(const Expr& e, const Expr& var);

// ---------------------------------------------------------------- modular evaluation

// Evaluate a rational expression at many points modulo a prime p: each row
// of `points` gives values for `vars`. A result is nullopt where a
// denominator vanishes mod p. I needs p = 1 mod 4. Calls, constants and
// non-integer powers raise UnsupportedDomainError.
std::vector<std::optional<uint64_t>> evaluate_mod(const Expr& e, const std::vector<Expr>& vars,
                                                  const std::vector<std::vector<uint64_t>>& points, uint64_t p);

}  // namespace wolfsymb

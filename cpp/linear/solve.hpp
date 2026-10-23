// Exact linear systems (V1 §5.7, milestone M4).
//
// Equations are expressions equal to zero, linear in the unknowns, with
// coefficients in Q(i)(parameters). The solution gives every pivot unknown
// as an expression in the free unknowns (those left undetermined).
//  - Numeric coefficients: sparse Gaussian elimination modulo primes
//    p = 1 (mod 4) (i maps to both square roots of -1 when it occurs), CRT
//    and rational reconstruction, then an exact check of every equation.
//  - Parameters: evaluation at random points modulo primes, univariate
//    rational interpolation in each parameter (dense, recursive), CRT and
//    rational reconstruction, checked exactly; small systems use exact
//    fraction-free elimination over Q(i)(parameters) directly.
#pragma once

#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

struct LinearSolution {
    bool consistent = true;
    std::vector<Expr> unknowns;   // in the given order
    std::vector<Expr> values;     // value of each unknown (free unknowns map to themselves)
    std::vector<Expr> free;       // unknowns left undetermined
    long rank = 0;
    std::string method;           // "modular", "interpolation" or "elimination"
};

// method: "auto" (default), "modular" (numeric coefficients), "interpolation"
// (parameters, modular evaluation and reconstruction) or "elimination"
// (exact fraction-free elimination over the coefficient field).
LinearSolution solve_linear(const std::vector<Expr>& equations, const std::vector<Expr>& unknowns,
                            const std::string& method = "auto");

}  // namespace wolfsymb

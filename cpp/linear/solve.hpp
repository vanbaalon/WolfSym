// Exact linear systems (V1 §5.7, milestone M4).
//
// Equations are expressions equal to zero, linear in the unknowns, with
// coefficients in Q(i)(parameters). The solution gives every pivot unknown
// as an expression in the free unknowns (those left undetermined).
//  - Numeric coefficients: sparse Gaussian elimination modulo primes
//    p = 1 (mod 4) (i maps to both square roots of -1 when it occurs), CRT
//    and rational reconstruction, then an exact check of every equation.
//  - One parameter: evaluation at random points modulo primes, univariate
//    rational interpolation, CRT and rational reconstruction, checked
//    exactly. Several parameters: exact Gauss-Jordan elimination (entries in canonical form) over
//    Q(i)(parameters), carried out in the polynomial ring of the parameters alone (method "paramring", the
//    default; the unknowns as ring variables, method "elimination", make every gcd several times slower).
#pragma once

#include <cstdint>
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
    std::vector<Expr> nonzero_pivots;  // sufficient generic-domain certificate (exact elimination)
};

// method: "auto" (default), "modular" (numeric coefficients), "interpolation"
// (parameters, modular evaluation and reconstruction) or "elimination"
// (exact Gauss-Jordan elimination over the coefficient field, canonical entries).
LinearSolution solve_linear(const std::vector<Expr>& equations, const std::vector<Expr>& unknowns,
                            const std::string& method = "auto");

// The system over F_p (word-size prime p): numeric coefficients reduced
// modulo p, values with integer coefficients in 0 .. p-1.
LinearSolution solve_linear_mod(const std::vector<Expr>& equations, const std::vector<Expr>& unknowns, uint64_t p);

}  // namespace wolfsymb

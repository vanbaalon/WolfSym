// Integer-relation discovery among numerical constants (LLL on the standard
// lattice, FLINT fmpz_lll). A result is only ever a *candidate*: it is re-checked
// in ball arithmetic at a higher precision, and proving it is a separate step
// (e.g. zeta_reduce for multiple zeta values).
#pragma once

#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

struct IntegerRelation {
    // "candidate": sum a_i x_i is consistent with zero at check_digits (not a proof);
    // "not_found": no relation with |a_i| <= max_coeff at this precision;
    // "insufficient_precision": the precision is below the usual requirement
    //   n * (digits of max_coeff) for the size of the search, and nothing was found.
    std::string status;
    std::vector<Expr> coefficients;  // integers (empty unless a candidate)
    long digits = 0;                 // working precision of the search
    long check_digits = 0;           // precision of the re-check
    double residual_log10 = 0;       // log10 |sum a_i x_i| bound at check_digits
};

IntegerRelation find_integer_relation(const std::vector<Expr>& values, long digits, const Expr& max_coeff);

// Bounded integer row lattice, returning {reduced basis, unimodular transformation}.
// textbook = false: FLINT fmpz_lll (delta 0.99); true: exact LLL with delta 3/4 (Cohen 2.6.3's basis, ties rounded to
// even, computed by the integral Algorithm 2.6.7),
// which gives the basis of Mathematica's LatticeReduce in most cases (dependent rows always use FLINT).
std::vector<std::vector<std::vector<Expr>>> lattice_reduce(const std::vector<std::vector<Expr>>& rows, bool textbook = false);

// Hermite normal form of an integer matrix A (rows): {H} or, with transform, {U, H} with U unimodular and U.A = H
// (Mathematica's HermiteDecomposition). H: nonzero rows first, positive pivots, entries above a pivot in [0, pivot).
// H comes from FLINT's fmpz_mat_hnf (Pernet-Stein for large inputs). U comes from the transform of A restricted to
// H's pivot columns, which has full column rank, so rank-deficient inputs stay fast; U is not unique.
std::vector<std::vector<std::vector<Expr>>> hermite_decomposition(const std::vector<std::vector<Expr>>& rows,
                                                                   bool transform);

}  // namespace wolfsymb

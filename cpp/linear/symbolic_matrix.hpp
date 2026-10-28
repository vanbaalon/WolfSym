// Exact determinants and inverses of square matrices over Q(x1, ..., xk) (core plan W9-6): the entries are put over
// one polynomial ring Q[x1, ..., xk] (FLINT fmpq_mpoly), each row is cleared of its denominators, and the
// fraction-free elimination of Bareiss runs on the polynomial matrix (every division exact, so the intermediate
// entries are minors and do not swell). The inverse is the fraction-free Gauss-Jordan form of [M | I], which ends as
// [d I | adj]: entry (i, j) of the inverse is adj_ij L_j / d with L_j the denominator cleared from row j, reduced by
// one gcd per entry.
//
// E. H. Bareiss, "Sylvester's identity and multistep integer-preserving Gaussian elimination", Math. Comp. 22
// (1968); P. Nakos, P. Turner, R. Williams, "Fraction-free algorithms for linear and polynomial equations", ACM
// SIGSAM Bulletin 31 (1997), for the Gauss-Jordan form.
#pragma once

#include <optional>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

struct SymbolicInverse {
    std::vector<Expr> values;   // row-major, n x n, each a cancelled quotient num/den
    Expr determinant;           // det of the input matrix
    bool polynomial = true;     // every entry of the input was a polynomial (no source denominators)
};

// nullopt when an entry is outside Q(symbols) (Gaussian numbers, functions, radicals: their relations would be
// lost in the polynomial ring), when the entries mix contexts, or for n = 0. The determinant of a singular matrix
// is 0; symbolic_inverse throws UnsupportedDomainError("Inverse: singular matrix").
std::optional<Expr> symbolic_det(const std::vector<Expr>& entries, size_t n, bool* polynomial = nullptr);
std::optional<SymbolicInverse> symbolic_inverse(const std::vector<Expr>& entries, size_t n);

}  // namespace wolfsymb

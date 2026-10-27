// Internal: factorisation over Q of one polynomial of a poly_detail::Space (W8-1), shared by factor() and
// factor_product_fast().
#pragma once

#include <utility>
#include <vector>

#include "poly/rational.hpp"

namespace wolfsymb::poly_detail {

// p (nonzero, no I) = constant * prod f_i^k_i with every f_i irreducible over Q, content 1 and a positive leading
// coefficient in the space's LEX order. Factorisation over Q is unique, so the result does not depend on the
// algorithm: a polynomial in one generator goes through fmpz_poly_factor (Zassenhaus/van Hoeij on the dense
// univariate polynomial, several times faster than fmpq_mpoly_factor on small inputs), anything else through
// fmpq_mpoly_factor. False when FLINT fails.
bool factor_over_q(const Space& s, const MP& p, Num& constant, std::vector<std::pair<MP, long>>& factors);

}  // namespace wolfsymb::poly_detail

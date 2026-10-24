// Univariate rational function reconstruction over F_p from values at points.
#pragma once

#include <vector>

#include <flint/nmod_poly.h>

namespace wolfsymb {

// Rational reconstruction of a function given by values at points: returns
// (num, den) with den monic and deg num + deg den < #points, or nullopt.
bool rational_reconstruct(nmod_poly_t num, nmod_poly_t den, const std::vector<ulong>& xs, const std::vector<ulong>& ys,
                          ulong p);

}  // namespace wolfsymb

// Projection phase of CAD (core plan C5b) on FLINT multivariate polynomials: McCallum's projection (S. McCallum,
// "An improved projection operation for cylindrical algebraic decomposition", 1988/1998) with the coefficient chains
// of C. W. Brown ("Improved projection for cylindrical algebraic decomposition", J. Symbolic Comput. 32, 2001) and,
// for a conjunction with an equation, McCallum's reduced projection for equational constraints (ISSAC 1999). The
// result is a list of irreducible primitive pairwise distinct polynomials with the data the lifting engine uses
// (cpp/cad/lift.hpp: factors of the coefficients of the chain, of the discriminant, of the resultants).
#pragma once

#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "cad/lift.hpp"

namespace wolfsymb::cad {

using Terms = std::vector<std::pair<std::vector<int>, std::string>>;  // exponents over x_1..x_n, coefficient "p/q"

struct Projection {
    std::vector<PolyInput> polys;
    std::vector<Terms> terms;                                   // each projection polynomial over x_1..x_n
    std::vector<std::tuple<int, int, std::vector<int>>> res;
    std::vector<std::pair<int, std::vector<std::pair<int, int>>>> atoms;  // sign, (polynomial, exponent)
    int ec = -1;                                                // the equational constraint used, or -1
};

// atoms: the atom polynomials; ec_candidates: atoms that are equations among the top-level conjuncts.
Projection project(int n, const std::vector<Terms>& atoms, const std::vector<int>& ec_candidates, bool use_ec);

}  // namespace wolfsymb::cad

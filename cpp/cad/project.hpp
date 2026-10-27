// Projection phase of CAD (core plan C5b) on FLINT multivariate polynomials: Lazard's projection (D. Lazard, "An
// improved projection for cylindrical algebraic decomposition", 1994; validity: S. McCallum, A. Parusinski and
// L. Paunescu, J. Symbolic Comput. 92, 2019): leading and trailing coefficients, discriminants and resultants, with
// the trailing coefficient left out for polynomials that cannot vanish identically (C. W. Brown and S. McCallum,
// "Enhancements to Lazard's method for cylindrical algebraic decomposition", CASC 2020). The other coefficients
// are not projected (wave 6 projected McCallum's coefficient chains); the lifting evaluates them, exactly over
// rational samples, and finds an identically vanishing polynomial in the stack computation. For a conjunction with
// an equation f the top level
// keeps only PL(f) and the resultants res(f, g) (J. H. Davenport, A. S. Nair, G. K. Sankaran and A. K. Uncu,
// "Lazard-style CAD and equational constraints", ISSAC 2023); lower levels use the full projection. The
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

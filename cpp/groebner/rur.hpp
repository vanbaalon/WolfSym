// Rational univariate representation of the solutions of a zero-dimensional system.
//
// For a zero-dimensional ideal I in Q[x_1..x_n] with D = dim Q[x]/I and a linear form t
// that generates Q[x]/I (deg of its minimal polynomial mu = D; this holds for separating t
// when I is radical, and for many non-radical ideals), the distinct solutions are exactly
//     m(t) = 0,   x_i = g_i(t) / m'(t),
// with m the squarefree part of mu and deg g_i < deg m (Rouillier 1999; this form has much
// smaller coefficients than the lex shape basis). The multiplicity of a solution is the
// multiplicity of its t-value as a root of mu.
//
// Computed modulo primes from the grevlex Groebner basis: the multiplication matrix of the
// last variable on the standard monomials (normal forms by the F4 matrices), a random
// projection of the sequence t^k (transposed iteration), Berlekamp-Massey for m and the
// generating-series numerators for the g_i (Bostan-Salvy-Schost; Faugere-Mou sparse FGLM);
// then CRT and rational reconstruction, accepted when a further prime reproduces it.
#pragma once

#include <vector>

#include "groebner/f4.hpp"

namespace wolfsymb::gb {

struct RUR {
    std::vector<Num> weights;          // t = sum weights[i] x_i
    std::vector<Num> m;                // squarefree, low to high, monic: degree = number of distinct solutions
    std::vector<Num> mu;               // minimal polynomial of t, degree D: its factor multiplicities
                                       // are the solutions' multiplicities
    std::vector<std::vector<Num>> g;   // per variable, low to high
};

enum class RURStatus {
    Ok,
    NotZeroDimensional,  // infinitely many solutions (or none: the basis is {1})
    NotSeparating,       // the last variable does not generate the quotient algebra
};

// basis: the reduced grevlex Groebner basis over Q (as returned by groebner_q). The linear
// form is the last variable. dimension receives D (0 for the unit ideal, -1 if infinite).
RURStatus rur_last_variable(const std::vector<QPoly>& basis, int nvars, RUR& out, long& dimension, int threads = 0);

// The full solver: the grevlex basis of the input, the RUR with t the last variable, and if
// that variable does not separate, the system extended by t - sum c_i x_i (t a new last
// variable, small random c_i). Throws UnsupportedDomainError for positive-dimensional
// systems and for quotients that no linear form generates. dimension receives D (the number
// of solutions counted with multiplicity).
RUR rur(const std::vector<QPoly>& input, int nvars, long& dimension);

}  // namespace wolfsymb::gb

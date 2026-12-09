// Differential equations for Feynman integrals: ∂_x I = A(x, ε) I with A a matrix of rational functions.
//
//  - gauge transformations A' = T^-1 A T - T^-1 ∂_x T;
//  - singular points (finite poles rational in the parameters, and ∞) with their Poincaré rank and residues;
//    Fuchsian and ε-form checks;
//  - ε-factorisation by a constant gauge (step 3 of Lee's algorithm, arXiv:1411.0911): for a Fuchsian A with
//    residues A_k(ε), solve A_k(ε) X = (ε/μ) X A_k(μ) for all k (a linear system over Q(ε), μ a fixed number); an
//    invertible solution gives X^-1 A X = ε S(x);
//  - canonical systems ∂_x I = ε Σ_i M_i/(x - x_i) I solved order by order in ε as Goncharov polylogarithms:
//    I^(k)(x) = Σ_{j<=k} Σ_{|w|=j} M_{w1} ... M_{wj} G(x_{w1}, ..., x_{wj}; x) c_(k-j), the base point x = 0
//    (shuffle-regularised there, so c_k are the regularised boundary values at 0; Henn, arXiv:1304.1806).
//  - Lee's balances B = (1 - P) + k(x) P (P a projector, k = (x - x2)/(x - x1)): fuchsify lowers Poincaré ranks by
//    rank-one balances P = u v^T/(v.u) with A0 u = 0 at the bad point and v invariant at the partner (or v A0 = 0, u
//    invariant), chosen greedily; normalize moves residue eigenvalues into [-1/2, 1/2) at eps = 0 by balances
//    between a right eigenvector (λ < -1/2) and a left one (λ >= 1/2) at two points (Lee, arXiv:1411.0911; Fuchsia,
//    Gituliar-Magerya, arXiv:1701.04269); epsilon_form = fuchsify, normalize, epsilon_factor.
//    For a block-triangular A (after the permutation of block_triangular) the diagonal blocks are reduced first,
//    then the off-diagonal blocks made Fuchsian by I + d/(x - x0)^p with d + (ε/p)(a0 d - d c0) + b0/p = 0
//    (Fuchsia), then ε is factored out of the whole matrix.
//  - certified numerical transport of dI/dz_i = A_i(z) I (one or several variables, numeric parameters) along a
//    polygonal path, through the Pfaffian kernel of cpp/holonomic (Taylor steps with rigorous tail bounds after
//    Mezzarobba, arXiv:1607.01967).
// Not yet: the symbolic reduction of systems in several variables.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {
namespace de {

using Mat = std::vector<std::vector<Expr>>;

struct SingularPoint {
    Expr point;          // the pole (unused at infinity)
    bool infinity = false;
    long rank = 0;       // Poincaré rank: pole order - 1 (0: Fuchsian there)
    Mat residue;         // the coefficient of 1/(x - p) (of 1/t, t = 1/x, with dx = -dt/t^2 at ∞)
};

Mat gauge_transform(const Mat& A, const Mat& T, const Expr& x);
std::vector<SingularPoint> singular_points(const Mat& A, const Expr& x);
bool is_fuchsian(const Mat& A, const Expr& x);
// A = ε S(x) with S free of ε.
bool is_epsilon_form(const Mat& A, const Expr& eps);
// A constant (x-independent) T(ε) with T^-1 A T = ε S(x); throws when none exists.
Mat epsilon_factor(const Mat& A, const Expr& x, const Expr& eps);
// The solution of ∂_x I = A I (A in ε-form, Fuchsian, poles at points rational in the parameters) through ε^order,
// boundary[k] = the regularised value of I^(k) at x = 0. Result: one expression per component, Σ_k ε^k I^(k)(x).
std::vector<Expr> solve_canonical(const Mat& A, const Expr& x, const Expr& eps, const Mat& boundary, int order);

// The balance (1 - P) + k(x) P between x1 and x2 (either may be infinity).
Mat balance(const Mat& P, const Expr& x1, bool x1_inf, const Expr& x2, bool x2_inf, const Expr& x);
// (A', T) with A' = gauge_transform(A, T): A' Fuchsian; residue eigenvalues in [-1/2, 1/2) at eps = 0; ε-form.
std::pair<Mat, Mat> fuchsify(const Mat& A, const Expr& x);
std::pair<Mat, Mat> normalize(const Mat& A, const Expr& x, const Expr& eps);
std::pair<Mat, Mat> epsilon_form(const Mat& A, const Expr& x, const Expr& eps);
struct Transport {
    long rows = 0, cols = 0;
    std::vector<std::string> display, dump;  // entries row by row ("re + im*I"; exact ball dumps)
    std::vector<double> min_distance;        // per segment: a lower bound of the distance to the singular locus
    long prec = 0;
};
// Y(end) = T Y(start) along path[0] -> path[1] -> ... (points of C^d); A[i] = A_i(vars), rational with numeric
// coefficients; initial (rank x c, optional: empty) multiplies on the right.
Transport transport(const std::vector<Mat>& A, const std::vector<Expr>& vars, const std::vector<std::vector<Expr>>& path,
                    const Mat& initial, long digits);
// (P, block sizes): a permutation P with P^-1 A P block-lower-triangular, the finest by the dependency graph.
std::pair<Mat, std::vector<size_t>> block_triangular(const Mat& A);

}  // namespace de
}  // namespace wolfsymb

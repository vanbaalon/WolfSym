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
// Not yet: the balance transformations of Lee's algorithm that make a system Fuchsian and normalise its
// eigenvalues (Fuchsia, Libra), several variables, numerical transport.
#pragma once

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

}  // namespace de
}  // namespace wolfsymb

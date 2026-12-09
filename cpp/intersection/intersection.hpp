// Intersection numbers of twisted cocycles (univariate) and their uses for Feynman integrals: decomposition into
// master integrals and differential equations.
//
// A twist u(z) = prod P_i(z)^γ_i, ω = d log u = ω̂(z) dz with at most simple poles. Left forms φ_L = φ̂_L dz in
// H^1(∇_ω), right (dual) forms φ_R in H^1(∇_{-ω}). The intersection number (Cho–Matsumoto; Mastrolia–Mizera,
// arXiv:1810.03818, whose normalisation without 2πi is used):
//
//   <φ_L | φ_R> = Σ_{p ∈ poles of ω, ∞} Res_{z = p} (ψ_p φ_R),   ∇_ω ψ_p = φ_L near p,
//
// ψ_p the local Laurent solution: with ω̂ = Σ w_k t^k (t = z - p, or t = 1/z at ∞), (k + w_{-1}) c_k = f_{k-1} -
// Σ_{j>=0} w_j c_{k-1-j}. Coefficients are rational functions of the parameters (exponents, kinematics, D). Poles
// at the roots of an irreducible factor q(z) of degree n > 1 (algebraic poles) are summed without solving for the
// roots: the local computation is done once in the field K[α]/(q(α)) and Σ_roots = Tr_{K[α]/K} (Newton power sums),
// a global-residue treatment in the spirit of Weinzierl 2002.01930 and Fontana–Peraro 2304.14336. The exponents at
// the poles must not be integers (regulate them otherwise).
#pragma once

#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {
namespace intersection {

// ω̂ = ∂_z log u.
Expr dlog_twist(const Expr& u, const Expr& z);
// <φ_L | φ_R> for the twist with ω̂ = omega (φ's given by their coefficients of dz).
Expr intersection_number(const Expr& omega, const Expr& phi_left, const Expr& phi_right, const Expr& z);
// C_ij = <e_i | h_j>.
std::vector<std::vector<Expr>> intersection_matrix(const Expr& omega, const std::vector<Expr>& left,
                                                   const std::vector<Expr>& right, const Expr& z);
// The coefficients c with φ = Σ c_i e_i in cohomology: c = <φ|h> C^-1.
std::vector<Expr> decompose(const Expr& omega, const Expr& phi, const std::vector<Expr>& left,
                            const std::vector<Expr>& right, const Expr& z);
// The connection matrix Ω for ∂_x e_i = Σ_j Ω_ij e_j: Ω = <(∂_x + ω_x) e | h> C^-1, with ω_x = ∂_x log u.
std::vector<std::vector<Expr>> connection_matrix(const Expr& u, const std::vector<Expr>& left,
                                                 const std::vector<Expr>& right, const Expr& z, const Expr& x);
// Two variables by recursive fibration (Mizera 1711.00469; Frellesvig, Gasparotto, Laporta, Mandal, Mastrolia,
// Mattiazzi, Mizera 1910.11852): forms φ(z1, z2) dz1 ∧ dz2, inner bases e_i, h_j in z2 (z1 a parameter) with
// C = <e|h>, connection Ω in z1; φ_L = Σ φ_i e_i, v_j = <e_j|φ_R>, and <φ_L|φ_R> = Σ_p Res_(z1 = p) ψ·v with
// ∂ψ + ψ Ω = φ (Laurent ansatz at each pole of Ω, φ, v and at ∞; higher-order poles of Ω allowed when the
// leading matrix is invertible). Outer poles must be rational in the parameters.
Expr intersection_number_2(const Expr& u, const Expr& phi_left, const Expr& phi_right, const Expr& z1, const Expr& z2,
                           const std::vector<Expr>& inner_left, const std::vector<Expr>& inner_right);
// φ = Σ c_i e_i for two-variable bases e (left), h (right): c = <φ|h> C^-1.
std::vector<Expr> decompose_2(const Expr& u, const Expr& phi, const std::vector<Expr>& left, const std::vector<Expr>& right,
                              const Expr& z1, const Expr& z2, const std::vector<Expr>& inner_left,
                              const std::vector<Expr>& inner_right);
// The number of master integrals: the number of solutions of ω̂ = 0 (critical points of log u; Lee–Pomeransky).
long critical_points(const Expr& omega, const Expr& z);

}  // namespace intersection
}  // namespace wolfsymb

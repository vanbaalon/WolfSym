// Certified transport of Pfaffian (integrable matrix) systems along paths, and certified sums of Horn-type
// double/multiple series (hypergeometric engine HG5, docs/plan-hypergeometric.md; HGE-1 §9.1-9.2).
//
// A Pfaffian system in d variables z = (z_1, ..., z_d) is
//     dY/dz_i = A_i(z) Y,   A_i = N_i(z) / D(z)   (rank x rank matrices of polynomials over a common denominator),
// integrable (dA_j/dz_i - dA_i/dz_j - [A_i, A_j] = 0; checked symbolically in Python, wolfsymb.hypergeom.horn).
// Along a straight segment z(t) = P + t (Q - P), t in [0, 1], it becomes the matrix ODE
//     D(z(t)) Y'(t) = N(t) Y(t),   N(t) = sum_i (Q_i - P_i) N_i(z(t)),
// whose singular points are the roots of the polynomial D(z(t)) in the t-plane. The transport generalises the
// scalar kernel of holonomic.cpp (NumGfun design, Mezzarobba arXiv:1002.3077, 1607.01967) to first-order
// matrix systems:
//
//  * Taylor steps t0 -> t1 inside the disk of convergence (certified root enclosures of D(z(t))), coefficients
//    by the recurrence d_0 (n+1) y_{n+1} = sum_i N_i y_{n-i} - sum_{i>=1} d_i (n-i+1) y_{n-i+1}, summed in
//    floating point (midpoints);
//  * a rigorous tail: with the residual q = D Y_N' - N Y_N (computed in ball arithmetic, so it also accounts
//    for every rounding error), the error e = Y - Y_N solves e' = A e - q/D, e(0) = 0. With the Cauchy
//    majorants A << M/(1 - t/rho'), 1/D << B/(1 - t/rho') (rho' between |h| and the distance to the roots,
//    B >= 1/min |D| on |t| = rho', M = B sum_k ||N_k|| rho'^k in the max-row-sum norm), the majorant equation
//    gives per column ||e(h)||_inf <= (1 - |h|/rho')^(-(M rho' + 1)) B sum_m ||q_m|| |h|^(m+1)/(m+1);
//  * a segment meeting the singular locus (a root disk of D(z(t)) touching [0, 1], or D identically zero on the
//    segment) is refused (UnsupportedDomainError); precision escalates until the requested accuracy.
//
// Horn sums: F(z) = scale * sum_n c_n z^n with c_n = prod_j (alpha_j)_{l_j . n} / prod_k (beta_k)_{m_k . n}
// (index vectors l_j, m_k in {0, 1}^d; factorials are the factors (1)_{n_i}); the sums of theta^b F
// (theta_i = z_i d/dz_i, multiplier n^b) over |n| < N with a rigorous tail bound:
//   |(alpha)_s| <= s! (s+1)^(A-1), A = max(1, ceil|alpha|);  |(beta)_s| >= s! / (C_beta (s+1)^delta+),
//   delta = 1 - Re beta (finite product below J = ceil(2|beta|) + 2, then 1 - u >= exp(-u - u^2));
//   factorials with equal index vectors cancel, the others by (sum_S n_i)! <= |S|^(sum_S n_i) prod_S n_i! and
//   (sum_S n_i)! >= prod_S n_i!; so |c_n z^n n^b| <= C (k+1)^E g^k (k = |n|, g = max_i G_i |z_i|) and
//   sum_{k>=N} <= C (N+1)^p g^N / (1 - q), p = E + d - 1, q = ((N+2)/(N+1))^p g < 1.
#pragma once

#include <string>
#include <vector>

#include "holonomic/holonomic.hpp"

namespace wolfsymb::holo {

// A polynomial in d variables: sum_k coef[k] z^exps[k].
struct MPoly {
    std::vector<std::vector<int>> exps;
    std::vector<Source> coef;
};

// dY/dz_i = (num[i] / den) Y; num[i][r * rank + c] is the (r, c) entry.
struct PfaffianSystem {
    int nvars = 0;
    int rank = 0;
    MPoly den;
    std::vector<std::vector<MPoly>> num;
};

struct TransportResult {
    BallMatrix matrix;                 // T(path) * right (or T(path) when right is null)
    std::vector<double> min_distance;  // per segment: a lower bound of the distance (in |z - z(t)|, max-norm
                                       // scaled by the segment length) to the singular locus along the segment
};

// The transport matrix along the polygon path[0] -> path[1] -> ... (each a point of C^d):
// Y(end) = T Y(start). right: rank x c matrix of input balls (initial data), or null for T itself.
TransportResult pfaffian_transport(const PfaffianSystem& sys, const std::vector<std::vector<Source>>& path,
                                   const std::vector<std::vector<Source>>* right, const ConnectOptions& opt);

// (shift)_{ell . n}
struct HornFactor {
    Source shift;
    std::vector<int> ell;
};

struct HornSum {
    int nvars = 0;
    std::vector<HornFactor> num, den;
    Source scale;  // the coefficient c_0
};

struct HornSumResult {
    std::vector<std::string> dump;     // one ball per requested theta multi-index
    std::vector<std::string> display;
    long terms = 0;                    // total-degree truncation N (|n| < N summed)
    long prec = 0;
    double tail = 0;                   // the tail bound added to every entry (before the theta factor)
    double ratio = 0;                  // g = max_i G_i |z_i| (the bound needs g < 1)
};

// Certified sums of theta^b F at z for each b in thetas (theta^0 F = F). Throws NoCertifiedMethod when the
// tail lemma does not apply (index vectors outside {0, 1}, a divergent factorial balance, g >= 1) and
// ParameterPole when a lower parameter (beta)_s vanishes.
HornSumResult horn_sum(const HornSum& h, const std::vector<Source>& z, const std::vector<std::vector<int>>& thetas,
                       long digits, long max_prec = 1 << 16);

// The roots (centre dump, radius upper bound) of the restriction D(z(t)) of the denominator to the segment
// P -> Q, in the t-plane (t = 0 at P, t = 1 at Q); empty when D is constant along the segment. Throws
// UnsupportedDomainError when D vanishes identically on the segment.
std::vector<std::pair<std::string, double>> pfaffian_segment_singularities(const PfaffianSystem& sys,
                                                                          const std::vector<Source>& P,
                                                                          const std::vector<Source>& Q, long digits);

}  // namespace wolfsymb::holo

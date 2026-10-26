// Certified analytic continuation of solutions of linear ODEs with polynomial coefficients
// (hypergeometric engine HG3, tickets HG-08/HG-09; docs/plan-hypergeometric.md, HGE-1 §8.2-8.3).
//
// The design follows NumGfun / ore_algebra.analytic (M. Mezzarobba, arXiv:1002.3077, 1607.01967):
//
//  * ordinary points: local Taylor expansions by the coefficient recurrence of the ODE, truncated where a
//    rigorous majorant bound of the tail (of the whole jet, all derivatives up to order r-1) is below the
//    working precision; steps stay inside the disk of convergence (a certified lower bound of the distance
//    to the zeros of the leading coefficient) with a safety factor; transition matrices multiplied along a
//    polygonal path;
//  * regular singular points: the canonical Frobenius basis t^(lambda+n_i) log^k(t)/k! + ... (with logarithms
//    when indicial roots differ by integers) from the theta-form of the operator, with a geometric majorant
//    of the coefficient vectors beyond the last indicial root and Cauchy bounds for derivatives;
//  * connection matrices: (Frobenius basis at s or jets at z_0) --path--> (jets at z_m or Frobenius basis
//    at s'), computed in one call with precision escalation.
//
// Every number is an Arb ball; coefficients and points are "sources" evaluated afresh at each working
// precision (exact rationals, closed expressions, or input balls), so raising the precision really
// tightens the result. Errors: UnsupportedDomainError (a path through a singular point, an irregular
// singular point given as regular, bad input), NumericalPrecisionError (accuracy not reached).
#pragma once

#include <functional>
#include <string>
#include <utility>
#include <vector>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/acb_poly.h>

namespace wolfsymb::holo {

// A number evaluated at a working precision (bits).
using Source = std::function<void(acb_t, slong)>;
Source exact_source(long num, long den = 1);      // a rational number
Source ball_source(const std::string& dump);       // an exact ball from ball_dump (re and im)

// Exact text form of a complex ball: "m e rm re | m e rm re" (decimal integers: mid = m 2^e, rad = rm 2^re,
// real part then imaginary part). ball_load is its inverse (exact).
std::string ball_dump(const acb_t z);
void ball_load(acb_t z, const std::string& s);

// The scalar operator sum_{k=0}^r p_k(z) D^k (D = d/dz); p[k][i] is the coefficient of z^i in p_k.
struct Ode {
    std::vector<std::vector<Source>> p;
    int order() const { return (int)p.size() - 1; }
};

// The theta-form sum_j t^j Q_j(theta) (theta = t d/dt) of an operator at a regular singular point, in the
// local coordinate t = sigma (z - s) (finite point) or t = sigma / z (infinity). Q[j][m]: coefficient of
// theta^m in Q_j. groups: indicial roots grouped modulo the integers, decided exactly by the caller:
// roots leader + offsets[i] with multiplicities mult[i], offsets ascending from 0.
struct FrobGroup {
    Source leader;
    std::vector<long> offsets;
    std::vector<int> mult;
};
struct LocalBasis {
    std::vector<std::vector<Source>> Q;
    std::vector<FrobGroup> groups;
    bool at_infinity = false;
    Source point;  // s (unused at infinity)
    Source sigma;
    int dimension() const;  // number of basis elements (= order of the operator)
};

// Matrices of balls as exact dumps (row-major) plus display strings.
struct BallMatrix {
    long rows = 0, cols = 0;
    std::vector<std::string> dump;     // ball_dump of each entry
    std::vector<std::string> display;  // "re + im*I" with the requested digits (radius shown when large)
    long prec = 0;                     // working precision that reached the accuracy
    long steps = 0;                    // Taylor steps taken
    long terms = 0;                    // largest truncation order used
};

struct ConnectOptions {
    long digits = 30;
    long max_prec = 1 << 16;
    double safety = 0.5;  // step <= safety * (distance to the nearest singularity)
};

// The connection matrix along a polygonal path z_0, ..., z_m (consecutive points joined by segments):
//   (dst ? Phi_dst(z_m)^(-1) : I) * T(z_m <- z_0) * (src ? Phi_src(z_0) : I) * (right ? right : I)
// Phi_s(z) = matrix whose columns are the jets (f, f', ..., f^(r-1)) at z of the Frobenius basis at s, with
// the principal branch of log t at z (arg t in (-pi, pi]). right: r x c matrix of input balls (initial jets).
BallMatrix connect(const Ode& ode, const std::vector<Source>& path, const LocalBasis* src, const LocalBasis* dst,
                   const std::vector<std::vector<Source>>* right, const ConnectOptions& opt);

// Coefficients u_{n,l} (n < nterms) of the canonical Frobenius basis elements: result[e][n][l] dumped balls,
// element e = (group, root index, k) in order; y_e = t^lambda sum_n sum_l u_{n,l} t^n log^l(t)/l!.
std::vector<std::vector<std::vector<std::string>>> frobenius_coefficients(const LocalBasis& basis, long nterms,
                                                                          long digits);

// A radius below which the local Frobenius series are certified by the majorant used here (the root of
// sum_j |lc Q_j / lc Q_0| x^j = 1, which is <= the distance to the nearest other singular point).
double frobenius_radius(const LocalBasis& basis);

// Upper bounds, one per basis element e, of sum_{n >= N} sum_l |u_{n,l}| tau^n L^l / l! (the truncation error of
// the series part of y_e = t^lambda sum_n sum_l u_{n,l} t^n log^l(t)/l! for |t| <= tau, |log t| <= L).
std::vector<double> frobenius_remainder(const LocalBasis& basis, long N, double tau, double logbound, long digits);

// Certified enclosures of the zeros of the leading coefficient p_r: disks (centre dump, radius upper bound).
std::vector<std::pair<std::string, double>> singular_disks(const Ode& ode, long digits);

// Arb oracles and initial data (principal branches):
//   kind "2f1" (params a, b, c), "pfq" (params a.., b.. with p given), "1f1" (a, b), "u" (a, b), "0f1" (b):
//   the jet (F, F', ..., F^(order-1)) at z by Arb's acb_hypgeom_* functions.
//   flags (2f1): Arb's exact-integer-difference flags (ACB_HYPGEOM_2F1_AB, _AC, _BC, _ABC), decided by the caller.
std::vector<std::string> arb_hyp_jet(const std::string& kind, const std::vector<Source>& params, long p,
                                     const Source& z, long order, long digits, bool regularized, int flags = 0);

// A 2F1 transformation as a sum of terms coefficient * 2F1(a_i, b_i; c_i; w_i), each series summed directly
// (|w_i| < 1 required; Arb's acb_hypgeom_2f1_direct with its tail bound); returns the total and each term.
std::vector<std::string> eval_2f1_terms(const std::vector<std::vector<Source>>& terms, long digits);

// Ball matrix product / inverse / difference for compositions done in Python (dumps in, dumps out).
BallMatrix matrix_op(const std::string& op, long n1, long m1, const std::vector<std::string>& a, long n2, long m2,
                     const std::vector<std::string>& b, long digits);

}  // namespace wolfsymb::holo

// Integration-by-parts reduction of Feynman integrals to master integrals (Laporta's algorithm with finite-field
// sampling and rational reconstruction in the dimension d).
//
//   I(a_1, ..., a_N) = ∫ prod_l d^d k_l / prod_b D_b^(a_b),
//
// D_b quadratic in the loop momenta k_l and the external momenta p_e (literally as given: D = q^2 - m^2 or q^2 + m^2,
// the IBP algebra does not depend on the signature), N = L(L+1)/2 + L E propagators (irreducible numerators
// included, with a_b <= 0). Kinematic invariants p_e . p_f and masses are rational numbers in this version; the
// result is exact in d.
//
// Method (Laporta, hep-ph/0102033; finite fields: von Manteuffel–Schabinger 1406.4513, Peraro 1608.01902 /
// FiniteFlow 1905.08019; equation selection by a numeric probe as in Kira 1705.05610):
//  - IBP identities 0 = ∫ ∂/∂k_i . q_j [1 / prod D^a] for q_j in {k, p}, from shift templates computed once
//    (q_j . ∂_{k_i} D_b written back in the D's);
//  - zero (scaleless) sectors by the Lee–Pomeransky criterion: Σ c_b x_b ∂_b (U + F) = U + F has a solution c
//    (Lee–Pomeransky 1308.6676);
//  - seeds in every non-zero subsector of the targets, integrals ordered by (lines, sector, dots, numerator
//    powers, indices), Gaussian elimination from the most complex integral down over Z/p;
//  - a first probe selects the independent equations; samples in d over several 62-bit primes; Thiele
//    interpolation in d, CRT and rational reconstruction, checked on an extra prime.
// The masters are the integrals left without a pivot. Sector symmetries (Pak 1111.0868, as in LiteRed): sectors
// whose Symanzik polynomials U, F agree up to relabelling of the Feynman parameters are mapped to one
// representative, and I(a) = I(σ a) is added for numerator-free integrals. With numerators, a loop-momentum map
// k -> A k + B p (det A = ±1) realising σ on the lines of the sector is solved for (line momenta matched up to sign,
// as in LiteRed / Kira) and the numerators are rewritten in the target's propagators.
// Optional syzygy seeding (Gluza–Kajda–Kosower 1009.0472, Larsen–Zhang 1511.01071, NeatIBP 2305.08783): in the Baikov
// representation, vectors a with Σ a_i ∂_i P = b P and z_i | a_i on the sector's lines give IBP relations without
// dots; the syzygies come from a degree-bounded linear ansatz (Schabinger 1111.4220), solved mod p and lifted to Q.
#pragma once

#include <string>
#include <tuple>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {
namespace ibp {

struct FamilySpec {
    std::vector<Expr> loop;          // loop momentum symbols k_1..k_L
    std::vector<Expr> external;      // independent external momentum symbols p_1..p_E
    std::vector<Expr> propagators;   // D_1..D_N, polynomials of degree 2 in the momenta (+ constants)
    std::vector<std::tuple<int, int, Expr>> kinematics;  // p_e . p_f = value (rational), e <= f
};

using Index = std::vector<int>;

struct Options {
    int max_dots = -1;        // seeds: extra powers above 1 on positive indices (default: from the targets)
    int max_numerator = -1;   // seeds: total negative power (default: from the targets)
    int threads = 0;          // samples in parallel (0: the thread setting)
    int symmetries = 2;       // sector symmetries: 0 none, 1 numerator-free I(a) = I(σa), 2 also with numerators
    int syzygy_degree = 0;    // > 0: add dot-free IBP relations from Baikov syzygies of this degree in every sector
    bool laporta = true;      // the standard seeds (false: syzygy relations and symmetries only)
};

struct Reduction {
    std::vector<Index> targets;
    std::vector<Index> masters;                 // sorted from the most complex
    std::vector<std::vector<Expr>> coefficients;  // coefficients[t][m], rational functions of d
    std::vector<unsigned> zero_sectors;         // bit masks found scaleless
    long equations = 0, selected = 0, integrals = 0, samples = 0, primes = 0, symmetry_relations = 0, syzygy_relations = 0;
};

// The reduction of each target to masters; d is the symbol for the dimension in the result.
Reduction reduce(const FamilySpec& family, const std::vector<Index>& targets, const Expr& d, const Options& opts = {});
// Whether the sector (bit b set: a_b > 0) is scaleless (zero in dimensional regularisation).
bool sector_is_zero(const FamilySpec& family, unsigned mask);
// U + F (Symanzik polynomials) of the family, in the symbols x_1..x_N.
std::pair<Expr, Expr> symanzik(const FamilySpec& family, const std::vector<Expr>& x);

}  // namespace ibp
}  // namespace wolfsymb

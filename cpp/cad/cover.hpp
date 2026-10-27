// Cylindrical algebraic coverings (core plan C5b): deciding closed prenex formulas and finding one real witness of a
// formula without a full CAD. E. Abraham, J. H. Davenport, M. England and G. Kremer, "Deciding the consistency of
// non-linear real arithmetic constraints with a conflict driven search using cylindrical algebraic coverings",
// J. Log. Algebr. Methods Program. 119 (2021); quantifier alternation and Boolean structure as in J. Nalbach and
// G. Kremer, "Extensions of the cylindrical algebraic covering method for quantifiers", arXiv 2411.03070 (2024).
// Reimplemented from the papers; the structure of cvc5's coverings module (BSD-3-Clause) was consulted.
//
// The search assigns x_1, x_2, ... one at a time. At level k over the sample s = (s_1..s_(k-1)) the regions of x_k
// between consecutive real roots of the level-k formula polynomials are evaluated three-valued (atoms of higher level
// are unknown); a decided region is generalised to the largest interval bounded by roots of the polynomials its
// value depended on. Undecided parts are sampled and the rest of the prefix is decided recursively; the answer below
// comes back with a set of intervals (a covering of R at that level, or a single interval that already decides), and
// its *characterisation* (discriminants, the required leading coefficients, resultants that keep the interval bounds
// in place: Abraham et al., Algorithm 4) gives the interval around s_k on which the same answer holds. An existential
// level stops at the first true interval, a universal one at the first false interval; otherwise the intervals cover
// R and the opposite value holds.
//
// Correctness rests on McCallum's projection theory: when a polynomial that the generalisation needs vanishes
// identically over a sample, the covering is abandoned (CoverFailed) and the caller uses the complete Lazard CAD.
// Roots over rational samples are exact (integer factorisation); over algebraic samples they are isolated with
// validated numerics (simple roots, Newton inclusion) or exactly through norms and FLINT qqbar evaluation.
#pragma once

#include <utility>
#include <vector>

#include "cad/lift.hpp"
#include "cad/project.hpp"

namespace wolfsymb::cad {

struct CoverCoord {
    bool rational = true;
    Fq q;
    Qb a;
};

struct CoverStats {
    long samples = 0, intervals = 0, characterizations = 0, rational_roots = 0, numeric_roots = 0, exact_roots = 0,
         upgrades = 0, field_roots = 0;
};

// A polynomial that the covering must generalise vanishes identically over a sample (or a limit was hit).
struct CoverFailed : UnsupportedDomainError {
    explicit CoverFailed(const char* why) : UnsupportedDomainError(std::string("cad: covering failed: ") + why) {}
};

// atoms: the atom polynomials (as for project()); specs: (atom polynomial, operator) per formula atom; tree: the
// formula over the specs (TreeInput as for Engine, root last); quant[k]: 1 exists, 2 forall for x_(k+1). Returns the
// truth of the closed formula Q_1 x_1 ... Q_n x_n f; for an all-existential prefix and witness != nullptr a satisfying
// point is stored there.
int cover_decide(int n, const std::vector<Terms>& atoms, const std::vector<std::pair<int, int>>& specs,
                 const std::vector<TreeInput>& tree, const std::vector<int>& quant, std::vector<CoverCoord>* witness,
                 CoverStats* stats = nullptr);

}  // namespace wolfsymb::cad

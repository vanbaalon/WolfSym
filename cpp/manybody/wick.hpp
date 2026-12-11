// Wick's theorem relative to the Fermi vacuum (flagship F4, PLAN-V4 §2.6 and §3 item 9; open-items plan track B).
//
// A product is coefficient × tensors × a string of operator groups <Φ| G_1 G_2 ... G_n |Φ>, each group a product of
// creation/annihilation operators that is normal-ordered with respect to the reference |Φ> (occupied orbitals filled).
// Its vacuum expectation value is the sum over full contractions that pair operators of different groups (the
// generalised Wick theorem): a†_i a_j → δ_ij for occupied, a_a a†_b → δ_ab for virtual orbitals, in that order only.
// Every label is an orbital index in one space (occupied or virtual); labels that are not external are summed.
// A product can require that a hub group is contracted at least once with each of a set of other groups (the
// connected terms of e^{-T} H e^{T} = Σ (H T^n)_c / n!).
//
// The contractions are enumerated depth-first (pair the leftmost open operator, which must be a quasi-annihilator,
// with each compatible later one; sign (−1)^(open operators between)); Kronecker deltas are resolved by substitution;
// the summed indices are then renamed canonically: the minimum over all renamings within each space of the sorted
// list of factors, each factor brought to its minimal form under its tensor's index symmetry group (signed
// permutations). Equal canonical terms merge; a term equal to minus itself is dropped.
#pragma once

#include <cstdint>
#include <vector>

#include "num/num.hpp"

namespace wolfsymb::manybody {

enum class Space : uint8_t { Occupied = 0, Virtual = 1 };

struct Op {
    bool dagger = false;
    uint32_t label = 0;
};

struct Factor {
    uint32_t tensor = 0;               // tensor name id
    std::vector<uint32_t> labels;
    bool operator==(const Factor& o) const { return tensor == o.tensor && labels == o.labels; }
    bool operator<(const Factor& o) const { return tensor != o.tensor ? tensor < o.tensor : labels < o.labels; }
};

struct Product {
    Num coeff{1};
    std::vector<Factor> factors;
    std::vector<std::vector<Op>> groups;   // left to right, each normal-ordered
    int hub = -1;                          // group that must connect to each group in `need` (−1: no condition)
    std::vector<int> need;
};

struct SignedPerm {
    std::vector<uint32_t> perm;   // new slot k takes old slot perm[k]
    int sign = 1;
};

struct Problem {
    std::vector<Space> space;                 // per label
    std::vector<char> external;               // per label
    std::vector<std::vector<SignedPerm>> symmetry;   // per tensor id: the whole group (identity may be omitted)
    std::vector<uint32_t> pool[2];            // canonical names of summed indices, per space, in order
};

struct Term {
    Num coeff;
    std::vector<Factor> factors;              // labels are externals or pool labels
};

struct Stats {
    size_t contractions = 0;   // full contractions found (before merging)
    size_t terms = 0;          // distinct terms after merging
};

// Σ over products of their vacuum expectation values, merged, in canonical order.
std::vector<Term> vacuum_expectation(const Problem& problem, const std::vector<Product>& products, Stats* stats = nullptr);

// Canonical form and merging of given terms (no operators): for comparing with other programs' output.
std::vector<Term> canonicalize(const Problem& problem, const std::vector<Term>& terms);

}  // namespace wolfsymb::manybody

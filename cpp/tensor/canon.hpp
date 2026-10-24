// Canonical form of a tensor monomial under slot symmetries, factor permutations and dummy
// renaming (the search behind wolfsymb.tensor.canonicalize_indices).
#pragma once

#include <array>
#include <utility>
#include <vector>

namespace wolfsymb::tensor {

// A permutation group with signs: perm[i] is the slot whose index moves to slot i.
using Group = std::vector<std::pair<std::vector<int>, int>>;

// Registers a group (its full closure) and returns its id.
int register_group(Group g);

struct TermInput {
    std::vector<int> head;               // rank of the factor's head name within the term
    std::vector<int> group;              // group id per factor
    std::vector<std::vector<int>> label; // label id per slot; a label used twice is a dummy
    std::vector<std::vector<int>> up;    // 1 for an upper index
    std::vector<std::vector<int>> space; // rank of the slot index's space
    std::vector<int> rank;               // per label: rank of its name (orders free indices)
    std::vector<int> flip;               // per label: 1 when its space has a metric
    bool anonymous = false;              // free labels of equal rank are interchangeable: no sign-based zero
};

struct Placed {
    int factor;                          // index of the factor in the input
    std::vector<int> perm;               // group element applied
    std::vector<std::array<int, 3>> slot;  // (1 dummy / 0 free, dummy number / label, up)
};

struct TermResult {
    int sign;                            // 0 when the term vanishes by its symmetries
    std::vector<Placed> placed;
};

// Branch and bound for the lexicographically least key (head rank, then per slot
// (dummy?, number or label rank, space, lower?)); dummies are numbered by first appearance.
TermResult canonical_term(const TermInput& in);

// Antisymmetrisation of the labels at the slots pos (factor, slot) of a monomial: the sum over
// permutations (one per coset of the transpositions in pairs, which exchange antisymmetric
// slots) of sign * canonical term, with equal canonical terms collected; zero sums are dropped.
std::vector<std::pair<long, TermResult>> antisymmetrize(const TermInput& in,
                                                        const std::vector<std::pair<int, int>>& pos,
                                                        const std::vector<std::pair<int, int>>& pairs);

}  // namespace wolfsymb::tensor

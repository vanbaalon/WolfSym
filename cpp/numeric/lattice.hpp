// Integer lattices beyond LLL: Howell forms, kernels modulo m, saturation, integer kernels, LLL with parameters and
// removal, and enumeration of short and close vectors. Matrices are lists of rows of exact numbers.
#pragma once

#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

using Rows = std::vector<std::vector<Expr>>;

// Howell form of the integer matrix A over Z/m (FLINT fmpz_mat_howell_form_mod): its nonzero rows, entries in
// [0, m). The row span over Z/m is that of A, and for every j the rows with zeros in the first j columns span the
// elements of the row span with zeros there.
Rows howell_form(const Rows& a, const Expr& m);

// A Z-basis, in Hermite normal form, of { z in Z^r : z.A = 0 mod m } for an r x c integer matrix A: the Howell form
// of [A | I_r] over Z/m gives generators of the kernel modulo m, and m Z^r is added.
Rows congruence_kernel(const Rows& a, const Expr& m);

// A Z-basis, in Hermite normal form, of span_Q(rows of A) intersected with Z^n, for a rational matrix A (any rank).
// RREF R of A over Q; with D the common denominator of R's non-pivot columns, the integer points are u.R with
// u in Z^rank and u.(D R_nonpivot) = 0 mod D: a congruence kernel, so the index needs no factorisation.
Rows saturate(const Rows& a);

// Hermite normal form by FLINT's modular algorithm (Domich-Kannan-Trotter): A of full column rank with at least as
// many rows as columns, D a positive multiple of the determinant of its row lattice L (the product of H's pivots).
// The caller vouches for D: with a wrong D the result is the Hermite form of the larger lattice L + D Z^n, which
// only the cheap necessary check (the pivot product divides D) can catch.
Rows hnf_modular(const Rows& a, const Expr& d);

// A Z-basis of { z in Z^r : z.A = 0 } (rows), from the unimodular transform of A's Hermite decomposition.
Rows integer_kernel(const Rows& a);

// LLL with explicit parameters: {B, U} with B = U.A (FLINT fmpz_lll, or fmpz_lll_with_removal when
// removal_bound_sq is positive: only the leading vectors whose squared Gram-Schmidt norm is at most the bound are
// kept, and B, U have that many rows).
std::vector<Rows> lattice_reduce_params(const Rows& a, double delta, double eta, const Expr& removal_bound_sq);

// BKZ (C. P. Schnorr, M. Euchner, Math. Programming 66 (1994)): LLL (FLINT, delta), then tours over
// blocks [j, j+block_size): a shortest vector of the block's projected lattice is found by Schnorr-Euchner
// enumeration (doubles, from an exact Gram matrix) and, when it is shorter than sqrt(delta) |b_j*|, inserted at j by
// unimodular gcd row operations and LLL of the leading rows. Tours stop when one changes nothing, or after
// max_tours (0: no limit). A block search past max_nodes keeps its best vector so far. Returns {B, U} with B = U.A,
// zero rows (dependent input rows) first as in LLL.
// prune: pruning coefficients for the block searches (see enumerate_lattice; empty: none).
std::vector<Rows> bkz_reduce(const Rows& a, long block_size, double delta, long max_tours, long max_nodes,
                             const std::vector<double>& prune = {});

// Schnorr-Euchner enumeration on the row lattice of the integer basis L (reduced first by LLL). short: all nonzero
// lattice vectors v with |v|^2 <= radius_sq, one of each pair +-v. close: the lattice vectors v with
// |v - target|^2 <= radius_sq (target rational, length n). Returns {vectors, coefficients} with v = coefficients.L,
// sorted by exact squared norm or distance; at most max_count of them. A negative radius_sq (close vectors only)
// means the squared distance of Babai's nearest-plane point, so the closest vector is always found. Throws past
// max_nodes enumeration nodes (in all trials). Floating-point bounds have a relative slack of 1e-9; every result is
// checked exactly. The basis is LLL-reduced, or BKZ-reduced with block size preprocess when that is at least 2.
// Pruning (Gama-Nguyen-Regev): coefficients p_0..p_{L-1}, nondecreasing in (0, 1] with p_{L-1} = 1; the projected
// squared norm of the top d of k levels must stay below p[ceil(d L / k) - 1] times the radius. Pruned searches may
// miss vectors; trials > 1 repeats the search on re-randomized, re-reduced bases (seeded) and merges the results.
std::vector<Rows> enumerate_lattice(const Rows& basis, const std::vector<Expr>* target, const Expr& radius_sq,
                                    long max_count, long max_nodes, const std::vector<double>& prune = {},
                                    long trials = 1, long preprocess = 0, unsigned long seed = 0);

}  // namespace wolfsymb

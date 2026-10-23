// Multiple polylogarithms in ball arithmetic: multiple zeta values and
// alternating (Euler) sums, harmonic polylogarithms (HPLs) and Goncharov's
// multiple polylogarithms G.
//
// Conventions:
//   ζ(s1..sk) = sum_{n1 > ... > nk >= 1} prod_j sign(s_j)^{n_j} / n_j^{|s_j|}
//     (a negative index marks an alternating sign in that slot; s1 != 1);
//   G(a1..an; y) = int_0^y dt/(t - a1) G(a2..an; t),  G(; y) = 1,
//     G(0^n; y) = log(y)^n / n!, trailing zeros by shuffle regularisation;
//   H(m1..mk; x) (Remiddi–Vermaseren, letters {-1, 0, 1}) = (-1)^{#(m_j = 1)} G(m; x),
//     so H(0; x) = log x, H(1; x) = -log(1 - x), H(-1; x) = log(1 + x).
// G is the iterated integral along the straight line from 0 to y. A letter
// lying exactly on that segment is passed on the side given by y -> y + i side 0
// (side = +1 by default, the convention of Maitre's HPL package for x > 1).
//
// Algorithms:
//   - MZVs (also): Akhilesh's double-tail series (2021), converging like 4^-n;
//     the evaluator is chosen by predicted cost.
//   - MZVs and Euler sums: the Hölder convolution at p = 2 (Borwein, Bradley,
//     Broadhurst, Lisoněk 2001), G(a; 1) = sum_j (-1)^j G(1 - a_j..1 - a_1; 1/2) G(a_{j+1}..a_n; 1/2),
//     with both factors summed as nested series converging like 2^-n. The
//     series are run letter by letter in fixed point (GMP integers scaled by
//     2^P), one pass over n for all suffixes of all words at once (a trie),
//     so a word of weight w costs O(w N) small-integer divisions, N ~ P.
//   - G and HPLs: the vector of all suffix values of the requested words obeys
//     dF_j = F_{j+1} dt/(t - a_j); it is continued along a path from 0 to y by
//     Taylor steps of ratio <= 1/2 (series at 0 with zero letters, then
//     recentred), with a certified tail bound. If y is itself a letter the last
//     piece is the series of the reversed word around y (Chen's path splitting,
//     the Hölder convolution in general form).
// All results are balls that contain the exact value (truncation tails are
// bounded rigorously; see the comments in the sources).
#pragma once

#include <vector>

#include <flint/acb.h>
#include <flint/arb.h>

namespace wolfsymb {
namespace polylog {

using SignedWord = std::vector<int>;  // MZV / Euler sum indices, nonzero

long weight(const SignedWord& s);
// The word in G form at y = 1: ζ(s) = (-1)^k G(a; 1), letters in {0, 1, -1}.
std::vector<int> mzv_to_letters(const SignedWord& s);
// Inverse of mzv_to_letters for words with letters in {0, 1, -1} that end in a
// nonzero letter: G(a; 1) = sign * ζ(s). Returns false if the word ends in 0.
bool letters_to_mzv(const std::vector<int>& a, SignedWord& s, int& sign);
// The dual of an MZV word (positive indices): reverse the 0/1 word and swap 0 <-> 1.
SignedWord mzv_dual(const SignedWord& s);

// Evaluators for MZVs: the Hölder convolution (all signed words) and
// Akhilesh's double-tail series (positive words; half as many terms, plus
// products of the partial sums). Auto picks the one with the smaller
// predicted cost for the batch (mzv_cost) and uses the value cache.
enum class MzvMethod { Auto = 0, Holder = 1, Akhilesh = 2 };

// ζ(s) to `prec` bits of relative accuracy (the ball is always correct; the
// working precision is raised until the accuracy is reached). Values are cached.
// Throws UnsupportedDomainError for divergent words (s1 = 1) or zero indices.
void mzv(arb_t out, const SignedWord& s, slong prec, MzvMethod method = MzvMethod::Auto);
// Many words at once; suffix sums are shared between words (out has words.size() entries).
void mzv_batch(arb_ptr out, const std::vector<SignedWord>& words, slong prec, MzvMethod method = MzvMethod::Auto);
// The evaluator Auto would use, and the predicted cost (limb operations) of a method.
MzvMethod mzv_choose(const std::vector<SignedWord>& words, slong prec);
double mzv_cost(const std::vector<SignedWord>& words, slong prec, MzvMethod method);

// HPL words: m- or a-notation (Maitre): a word with an entry |m| > 1 is in
// m-notation (m > 0 -> 0^{m-1} 1, m < 0 -> 0^{|m|-1} -1). Throws for mixed words.
std::vector<int> hpl_a_notation(const std::vector<int>& m);
// H(a; x) for an a-notation word, x anywhere in C (x on a cut: x + i side 0).
void hpl(acb_t out, const std::vector<int>& a, const acb_t x, slong prec, int side = 1);
void hpl_batch(acb_ptr out, const std::vector<std::vector<int>>& words, const acb_t x, slong prec, int side = 1);

// G(a; y): words are given as indices into a table of distinct letters
// (letter identity is decided by the caller; a letter that is exactly 0 is the
// zero letter). y_letter is the index of the letter equal to y, or -1.
void mpl_batch(acb_ptr out, const std::vector<std::vector<int>>& words, acb_srcptr letters, slong nletters,
               const acb_t y, long y_letter, slong prec, int side = 1);

// Shuffle product of two words with multiplicities.
std::vector<std::pair<std::vector<int>, long>> shuffle(const std::vector<int>& a, const std::vector<int>& b);
// Trailing zeros: G(u a 0^m) = sum_i log(y)^i / i! (-1)^{m-i} sum_{v in u ⧢ 0^{m-i}} G(v a).
// Returns, for each power i of log y, the zero-free words with integer coefficients.
std::vector<std::vector<std::pair<std::vector<int>, long>>> remove_trailing_zeros(const std::vector<int>& a);

void clear_cache();

}  // namespace polylog
}  // namespace wolfsymb

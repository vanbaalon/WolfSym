// The η-function engine (ETA-1, working convention C1):
//
//   η_{s1..sk}(u) = sum_{n1 > n2 > ... > nk >= 0} prod_j (u + i n_j)^(-s_j),   η_() = 1,
//
// written eta(u, s1, ..., sk) in expressions; multiple zeta values
// ζ_{s1..sk} = sum_{n1 > ... > nk >= 1} prod_j n_j^(-s_j) are mzv(s1, ..., sk)
// (printed zeta(s1, ..., sk)).
//
// An element is a finite sum  R(u) * prod_c η_{w_c}(u + c)  with R a canonical
// rational function (together) and at most one word per shift class: a shift
// c is reduced to its base point Re c + i frac(Im c), and the integer part
// is removed with the shift relation
//   η_w(v) - η_w(v + i) = v^(-s_k) η_{w'}(v + i)   (w' = w without its last letter).
// Products within a class are linearised by the quasi-shuffle (stuffle)
// product; products across classes stay products.
//
// Declared conventions (to be pinned against the Mathematica prototype):
//  - index order as above (s1 outermost);
//  - Σ[F](u) - Σ[F](u + i) = F(u), with the zero-mode fixed by "the purely
//    rational part of the result has no constant term at u = oo";
//  - words starting with 1 diverge; they are kept as formal symbols that obey
//    the shift relation, the derivative and the stuffle product (the
//    regularisation that drops log N from the truncated sums, which gives
//    η_1(u) = i ψ(-iu)); their large-u expansions and values at u = i are not
//    provided.
#pragma once

#include <map>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include <flint/acb.h>

#include "eta/pf.hpp"
#include "expr/expr.hpp"
#include "num/num.hpp"

namespace wolfsymb {

using EtaWord = std::vector<int>;

// ---------------------------------------------------------------- words

std::vector<std::pair<EtaWord, long>> stuffle(const EtaWord& a, const EtaWord& b);
// The memoised product itself (a reference into an immortal cache; no copy).
const std::vector<std::pair<EtaWord, long>>& stuffle_ref(const EtaWord& a, const EtaWord& b);
// Letters are nonzero integers: |s| is the index, a negative letter carries the
// twist -1, i.e. a factor (-1)^n in that slot:
//   η_w(u) = sum_{n1 > ... > nk >= 0} prod_j z_j^(n_j) (u + i n_j)^(-|s_j|).
long eta_weight(const EtaWord& w);  // sum of |s_j|
int eta_index(int letter);
int eta_twist(const EtaWord& w);    // product of the twists
// Indices of an eta(...) or mzv(...) call (throws unless positive integers).
EtaWord eta_indices(const Expr& call, size_t first);
Expr eta_call(const Expr& arg, const EtaWord& w);  // eta(arg, w...), 1 for the empty word
// ζ_w: zeta(s) for depth 1, mzv(s...) otherwise (1 for the empty word).
Expr mzv_expr(Context* ctx, const EtaWord& w);

// A word with leading letters 1 as a polynomial in η_1 with convergent words as
// coefficients (exact, by the quasi-shuffle (1) * (1^(j-1), v) = j (1^j, v) + ...):
// result[k] = {word: coefficient} multiplies η_1^k. Convergent words map to themselves.
std::vector<std::map<EtaWord, Num>> eta_regularize(const EtaWord& w);

// Asymptotic expansion at v -> oo: η_w(v) = sum_k e_k v^(-k), k < count
// (exact, cached per word; convergent words only).
std::vector<Num> eta_asymptotic(const EtaWord& w, long count);
// Taylor coefficient (1/n!) d^n η_w / du^n at the point a0 (an expression):
// MZVs when a0 = i m with m >= 1, eta(a0, ...) calls otherwise.
Expr eta_taylor_coeff(Context* ctx, const EtaWord& w, const Expr& a0, long n);
// η_w(i m) for m >= 1 in multiple zeta values (convergent words).
Expr eta_value_at_lattice(Context* ctx, const EtaWord& w, long m);

// Numerical value of η_w(u) (convergent words). Depth 1 uses the Hurwitz zeta
// function (rigorous); deeper words shift to a large argument and sum the
// exact asymptotic series, whose truncation error is estimated by the last
// term (strong evidence, not a rigorous bound; ETA-1 §4).
void eta_acb(acb_t out, const EtaWord& w, const acb_t u, slong prec);
// Parallel batch evaluation of words.size() eta-words at n_pts points:
// out[w_idx * n_pts + pt_idx] = eta_{words[w_idx]}(pts[pt_idx]).
void eta_acb_batch(acb_ptr out, const std::vector<EtaWord>& words, const acb_ptr pts, size_t n_pts, slong prec);

// ---------------------------------------------------------------- the algebra

class EtaAlgebra {
public:
    explicit EtaAlgebra(Expr var);

    using Factor = std::pair<Expr, EtaWord>;  // (base shift, nonempty word)
    using Mono = std::vector<Factor>;         // sorted by shift, one factor per class
    struct MonoLess {
        bool operator()(const Mono& a, const Mono& b) const;
    };
    // Coefficients are rational functions of u in partial-fraction form (PF).
    using Element = std::map<Mono, PF, MonoLess>;  // nonzero coefficients

    Context* ctx() const { return ctx_; }
    const Expr& var() const { return u_; }

    // Conversion: sums, products, nonnegative integer powers of coefficients
    // (anything free of eta) and eta(u + c, s...) calls with numeric c.
    Element from_expr(const Expr& e) const;
    Expr to_expr(const Element& f) const;

    Element scalar(const PF& c) const;
    Element scalar(const Expr& c) const { return scalar(PF::from_expr(c, u_)); }
    Element eta(const EtaWord& w, const Expr& shift) const;  // η_w(u + shift), canonical

    Element add(const Element& a, const Element& b) const;
    Element scale(const PF& c, const Element& a) const;
    Element mul(const Element& a, const Element& b) const;
    Element shift(const Element& f, const Expr& delta) const;  // F(u + delta), delta a Gaussian rational
    Element diff(const Element& f) const;
    Element sigma(const Element& f) const;
    // Analytic split f = f_+ + f_- relative to the horizontal line Im(u) = line_im:
    // f_+ is analytic in Im(u) > line_im, f_- is rational and analytic in Im(u) < line_im (decaying at infinity).
    std::pair<Element, Element> analytic_split(const Element& f, const Num& line_im = Num(0)) const;
    // NA continuum shift-ladder operator (R f)(u) = f_+(u + i/2) + f_-(u - i/2).
    Element half_shift_R(const Element& f, const Num& line_im = Num(0)) const;

private:
    std::pair<Expr, long> base_point(const Expr& c) const;          // c = base + i m
    Element shift_word(const Expr& base, const EtaWord& w, long m) const;  // η_w(u + base + i m) at base
    const Element& shift_word_ref(const Expr& base, const EtaWord& w, long m) const;  // the cached element
    Element sigma0(const PF& r, const EtaWord& w) const;  // Σ[r(u) η_w(u)], class 0
    Element sigma_rational(const PF& r) const;
    PF bernoulli_sigma(const std::vector<Expr>& p) const;  // Σ of a polynomial in u (coefficients low to high)
    PF euler_sigma(const std::vector<Expr>& p) const;      // P with P(u) + P(u + i) = p

    Context* ctx_;
    Expr u_;
    mutable std::mutex mu_;
    mutable std::map<std::tuple<std::string, EtaWord, long>, Element> shift_cache_;
};

}  // namespace wolfsymb

// η-series packets: exact truncated Laurent series at u = 0 whose coefficients are
// polynomials over Q(i) in transcendental "atoms" (multiple zeta values, γ_E, and any
// other u-free factor), for weak-coupling QSC perturbation theory.
//
//   ZetaRing       the coefficient ring: atoms, monomials, weights, reduction to the
//                  MZV Data Mine basis (zeta_reduce_word), conversion to and from Expr;
//   ZSeries        sum_k c[k] u^(val + k) + O(u^end): coefficients val..end-1 are known,
//                  those below val are zero; truncated arithmetic (product, inverse,
//                  powers, log, exp), weight filter and the Zhukovsky composition;
//   eta_series     η_w(u + i m) at u = 0 for any integer m (poles for m <= 0), straight
//                  from the shift relation and the lattice values η_w(i m) (no generic series);
//   eta_laurent    the Laurent expansion of an expression built from rational functions
//                  of u, eta(u + i m, w...), exp and log, each factor expanded only as far
//                  as the poles of its co-factors require (the depth plan);
//   eta_depth_plan that plan without computing anything.
//
// Conventions (docs_external/eta-conventions.md): η_w(u) = sum_{n1 > ... > nk >= 0}
// prod_j (u + i n_j)^(-s_j), s1 on the LARGEST index; ζ(s1..sk) likewise; words starting
// with 1 are regularised by dropping log N (η_1(i) = -i γ_E, stuffle with ζ(1) = γ_E).
//
// Weights: ζ(w) has weight |w|, γ_E and π weight 1, log 2 weight 1, other atoms 0. With
// max_weight >= 0 every product drops monomials of weight > max_weight (the quotient by an
// ideal of a graded ring, so it commutes with all the operations); the coefficient of u^n of
// η_w(u + i) is homogeneous of weight |w| + n, so such factors are expanded only through
// n = max_weight - |w|.
#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "eta/eta.hpp"
#include "expr/expr.hpp"
#include "mzv/reduce.hpp"
#include "num/num.hpp"

namespace wolfsymb {

// A ring and its caches are used by one thread at a time (products inside are parallel).
class ZetaRing {
public:
    enum class AtomKind : uint8_t { Zeta, Gamma, Other };
    struct Atom {
        AtomKind kind;
        ZetaWord word;  // Zeta: the convergent word (s1 != 1)
        Expr expr;      // Other: the factor
        int weight;
        int inverse = -1;   // the atom 1/expr, when created (products cancel the pair)
        long alg_q = 0;     // algebraic number b^(p/q) (q >= 2): atom^q = alg_power = b^p
        Num alg_power;
    };
    using Mono = std::vector<int>;     // sorted atom ids, with repetition
    using Poly = std::map<Mono, Num>;  // nonzero coefficients only

    explicit ZetaRing(Context* ctx, std::string even_basis = "pi");

    Context* ctx() const { return ctx_; }
    int zeta_atom(const ZetaWord& w);  // ζ(w), w nonempty and convergent
    int gamma_atom();
    int expr_atom(const Expr& e, int weight = 0);
    const Atom& atom(int id) const { return atoms_[id]; }
    size_t atom_count() const { return atoms_.size(); }
    int mono_weight(const Mono& m) const;
    int poly_weight(const Poly& p) const;  // the largest weight, -1 for 0

    // A u-free expression as a polynomial in atoms (π^(2k) = (6 ζ(2))^k, EulerGamma = γ_E, Zeta and mzv
    // calls become ζ atoms, divergent words regularised by stuffle with ζ(1) = γ_E; anything else is an atom).
    Poly from_expr(const Expr& e);
    Expr to_expr(const Poly& p) const;  // ζ(2) as π^2/6 with even_basis "pi"
    // Every ζ atom written in the Data Mine basis (results cached per atom).
    Poly reduce(const Poly& p);

    static void add_to(Poly& acc, const Poly& p, const Num& c);
    Poly mul(const Poly& a, const Poly& b, int max_weight = -1) const;
    Poly weight_filter(const Poly& p, int max_weight) const;
    static bool numeric(const Poly& p, Num* value = nullptr);  // a pure number (zero included)
    // 1/c for a nonzero coefficient: exact within the ring for a monomial (algebraic atoms b^(p/q) by
    // b^-p atom^(q-1), other atoms by a linked inverse atom); otherwise the atom 1/c.
    Poly inverse(const Poly& c);

    struct EtaCaches;  // lattice values and eta series of this ring (packet.cpp)
    EtaCaches& eta_caches() { return *eta_caches_; }

private:
    std::shared_ptr<EtaCaches> eta_caches_;
    Context* ctx_;
    std::string even_basis_;
    std::vector<Atom> atoms_;
    std::map<ZetaWord, int> zeta_ids_;
    ExprMap<int> expr_ids_;
    int gamma_id_ = -1;
    std::map<int, Poly> reduced_;           // per ζ atom
    std::map<Mono, Poly> reduced_mono_;
    bool special_ = false;  // some atom is algebraic or has an inverse: products normalise
    void normalize(Mono& m, Num& c) const;
    int inverse_atom(int a);     // per monomial (prefixes of sorted monomials are shared)
    const Poly& reduce_atom(int a);
    const Poly& reduce_mono(const Mono& m);
};

struct ZSeries {
    long val = 0;                      // power of c[0]
    std::vector<ZetaRing::Poly> c;     // known coefficients
    long end() const { return val + (long)c.size(); }  // the series is exact modulo u^end
    const ZetaRing::Poly& at(long k) const;            // coefficient of u^k (0 below val; throws at/after end)
};

namespace zseries {
ZSeries constant(const ZetaRing::Poly& p, long order);   // known through u^order
ZSeries monomial(const Num& c, long power, long order);  // c u^power through u^order
ZSeries add(const ZSeries& a, const ZSeries& b, const Num& cb = Num(1));
ZSeries scale(const ZetaRing& R, const ZSeries& a, const ZetaRing::Poly& c, int max_weight = -1);
ZSeries mul(const ZetaRing& R, const ZSeries& a, const ZSeries& b, int max_weight = -1);
ZSeries inv(ZetaRing& R, const ZSeries& a, int max_weight = -1);  // any nonzero leading coefficient
ZSeries pow(ZetaRing& R, const ZSeries& a, long n, int max_weight = -1);
ZSeries log(ZetaRing& R, const ZSeries& a, int max_weight = -1);        // val 0, numeric c[0] != 0
ZSeries exp(ZetaRing& R, const ZSeries& a, int max_weight = -1);        // val >= 0, numeric c[0]
ZSeries strip(const ZSeries& a);                       // leading zero coefficients removed
ZSeries truncate(const ZSeries& a, long end);          // exact modulo u^end (end may shrink only)
ZSeries weight_filter(const ZetaRing& R, const ZSeries& a, int max_weight);
ZSeries reduce(ZetaRing& R, const ZSeries& a);
// Zhukovsky composition: f[r] holds the series of f_r(w) in w; the result[k] is the series in w of
// [h^k] sum_r h^r f_r(w + h/w) = sum_{l=0..k} binomial(j, l) [w^j] f_(k-l), j = m + 2l (generalised
// binomial for j < 0), exact where every contributing f_(k-l) is known.
std::vector<ZSeries> zhukovsky(const ZetaRing& R, const std::vector<ZSeries>& f, long kmax, int max_weight = -1);
}  // namespace zseries

// η_w(u + i m) at u = 0 through u^order (inclusive), m any integer; max_weight as above.
ZSeries eta_series(ZetaRing& R, const EtaWord& w, long m, long order, int max_weight = -1);
// The same in the Data Mine basis (cached per ring).
ZSeries eta_series_reduced(ZetaRing& R, const EtaWord& w, long m, long order, int max_weight = -1);
// The valuation at u = 0 of η_w(u + i m): -max{|s_j| : k - j <= -m} for m <= 0, else 0.
long eta_valuation(const EtaWord& w, long m);

struct EtaPlanEntry {
    EtaWord word;
    long shift = 0;      // m in η_w(u + i m)
    long order = 0;      // the highest power of u needed (inclusive)
    long valuation = 0;  // its lowest power
    long weight = 0;     // |w| + order: the MZV weight the request needs (m >= 1)
    bool weight_capped = false;
};
struct EtaPlan {
    std::vector<EtaPlanEntry> entries;  // one per (word, shift), sorted
    bool exact = true;   // false: a negative power of a sum containing eta was planned with an estimated valuation
    long max_weight_needed = 0;
};
// The minimal depth of each eta(u + i m, w...) in e for the coefficient of u^order of e at u = 0.
EtaPlan eta_depth_plan(const Expr& e, const Expr& u, long order, int max_weight = -1);
// The Laurent series of e at u = 0 through u^order (inclusive), reduced to the Data Mine basis when `reduce`.
ZSeries eta_laurent(ZetaRing& R, const Expr& e, const Expr& u, long order, int max_weight = -1, bool reduce = true);

// zeta_reduce through the packet ring (memoised monomial reductions, no global expand): the reduced, expanded e,
// or an empty Expr when e is not a polynomial in MZVs and other atoms (an MZV inside a non-polynomial
// subexpression, an alternating or divergent word): zeta_reduce then takes its general path.
Expr zeta_reduce_ring(const Expr& e, const std::string& even_basis);

// Exactness self-checks (for tests and for users' packets), both numerical with Arb at `digits` digits:
// the largest |c_k - c_k^num| / max(1, |c_k|) over the coefficients of s = η_w(u + i m), where c_k^num is the
// Cauchy integral of η_w (Arb, eta_acb_batch) on |u| = 1/2 by the trapezoidal rule (its error is far below
// 10^-digits); and the largest |ζ(w) - reduced(w)| over the words (direct Arb MZVs against the reduction).
double eta_series_check(ZetaRing& R, const ZSeries& s, const EtaWord& w, long m, long digits = 30);
double zeta_reduce_check(const std::vector<ZetaWord>& words, long digits = 30);

}  // namespace wolfsymb

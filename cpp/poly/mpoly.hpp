// Internal helpers shared by the polynomial kernels (not a public header).
#pragma once

#include <algorithm>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <flint/fmpq_mpoly.h>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "expr/small_vector.hpp"
#include "poly/poly.hpp"

namespace wolfsymb::poly_detail {

// RAII wrapper for fmpq_mpoly.

class MP {
public:
    explicit MP(const fmpq_mpoly_ctx_struct* c) : c_(c) { fmpq_mpoly_init(p_, c_); }
    MP(const MP& o) : c_(o.c_) { fmpq_mpoly_init(p_, c_); fmpq_mpoly_set(p_, o.p_, c_); }
    MP(MP&& o) noexcept : c_(o.c_) { fmpq_mpoly_init(p_, c_); fmpq_mpoly_swap(p_, o.p_, c_); }
    MP& operator=(const MP& o) { if (this != &o) fmpq_mpoly_set(p_, o.p_, c_); return *this; }
    MP& operator=(MP&& o) noexcept { fmpq_mpoly_swap(p_, o.p_, c_); return *this; }
    ~MP() { fmpq_mpoly_clear(p_, c_); }

    fmpq_mpoly_struct* get() { return p_; }
    const fmpq_mpoly_struct* get() const { return p_; }
    const fmpq_mpoly_ctx_struct* ctx() const { return c_; }
    slong length() const { return fmpq_mpoly_length(p_, c_); }
    bool is_zero() const { return fmpq_mpoly_is_zero(p_, c_); }
    bool is_one() const { return fmpq_mpoly_is_one(p_, c_); }
    bool is_constant() const { return fmpq_mpoly_is_fmpq(p_, c_); }

    MP operator+(const MP& o) const { MP r(c_); fmpq_mpoly_add(r.p_, p_, o.p_, c_); return r; }
    MP operator-(const MP& o) const { MP r(c_); fmpq_mpoly_sub(r.p_, p_, o.p_, c_); return r; }
    MP operator*(const MP& o) const { MP r(c_); fmpq_mpoly_mul(r.p_, p_, o.p_, c_); return r; }
    MP neg() const { MP r(c_); fmpq_mpoly_neg(r.p_, p_, c_); return r; }
    MP pow(ulong k) const {
        MP r(c_);
        if (!fmpq_mpoly_pow_ui(r.p_, p_, k, c_)) throw ExpansionBudgetExceeded("polynomial power too large");
        return r;
    }
    MP exact_div(const MP& o) const {
        MP r(c_);
        if (!fmpq_mpoly_divides(r.p_, p_, o.p_, c_))
            throw Error("InternalError", "E_INTERNAL", "inexact polynomial division");
        return r;
    }

private:
    fmpq_mpoly_t p_;
    const fmpq_mpoly_ctx_struct* c_;
};

// Builds a polynomial from many rational terms in linear time. Pushing
// rational terms one by one onto an fmpq_mpoly rescales its shared content
// whenever a denominator changes (quadratic); the sink collects the terms,
// puts them over one common denominator and pushes integer numerators.
class TermSink {
public:
    explicit TermSink(const fmpq_mpoly_ctx_struct* c) : c_(c), nv_(fmpq_mpoly_ctx_nvars(c)) {}
    ~TermSink() {
        for (auto& q : coeffs_) fmpq_clear(&q);
    }
    TermSink(const TermSink&) = delete;
    TermSink& operator=(const TermSink&) = delete;

    void reserve(size_t n) {
        coeffs_.reserve(n);
        exps_.reserve(n * nv_);
    }
    void add(const fmpq_t c, const ulong* e) {
        if (fmpq_is_zero(c)) return;
        coeffs_.emplace_back();
        fmpq_init(&coeffs_.back());
        fmpq_set(&coeffs_.back(), c);
        exps_.insert(exps_.end(), e, e + nv_);
    }
    // Sorted, with like terms combined.
    MP finish() {
        MP r(c_);
        if (coeffs_.empty()) return r;
        fmpz_t L, m;
        fmpz_init_set_ui(L, 1);
        fmpz_init(m);
        for (auto& q : coeffs_) fmpz_lcm(L, L, fmpq_denref(&q));
        fmpz_mpoly_struct* z = r.get()->zpoly;
        const fmpz_mpoly_ctx_struct* zc = c_->zctx;
        fmpz_mpoly_fit_length(z, (slong)coeffs_.size(), zc);
        for (size_t i = 0; i < coeffs_.size(); ++i) {
            fmpz_divexact(m, L, fmpq_denref(&coeffs_[i]));
            fmpz_mul(m, m, fmpq_numref(&coeffs_[i]));
            fmpz_mpoly_push_term_fmpz_ui(z, m, exps_.data() + i * nv_, zc);
        }
        fmpz_mpoly_sort_terms(z, zc);
        fmpz_mpoly_combine_like_terms(z, zc);
        fmpz_one(fmpq_numref(r.get()->content));
        fmpz_set(fmpq_denref(r.get()->content), L);
        fmpq_mpoly_reduce(r.get(), c_);
        fmpz_clear(L);
        fmpz_clear(m);
        return r;
    }

private:
    const fmpq_mpoly_ctx_struct* c_;
    slong nv_;
    std::vector<fmpq> coeffs_;
    std::vector<ulong> exps_;
};

// ---------------------------------------------------------------- generators

enum class Mode { Laurent, Rational };

// A set of nodes for the walks over (mostly small) expressions: a linear scan of inline storage, a hash set only
// beyond it. The walks hold the root, so raw node pointers stay valid.
class NodeVisits {
public:
    NodeVisits() = default;
    NodeVisits(const NodeVisits&) = delete;
    NodeVisits& operator=(const NodeVisits&) = delete;
    bool insert(const Node* n) {   // true when n was not in the set
        for (size_t i = 0; i < n_; ++i)
            if (small_[i] == n) return false;
        if (n_ < kSmall) {
            small_[n_++] = n;
            return true;
        }
        return more_.insert(n).second;
    }

private:
    static constexpr size_t kSmall = 32;
    const Node* small_[kSmall];
    size_t n_ = 0;
    std::unordered_set<const Node*> more_;
};

// A map from nodes to values for the conversions of (mostly small) expressions: entries in insertion order with
// a linear search, and a hash index only once there are many. The entries hold their nodes.
template <class V>
class NodeMemo {
public:
    const V* find(const Expr& e) const {
        if (index_.empty()) {
            for (auto& [k, v] : entries_)
                if (k == e) return &v;
            return nullptr;
        }
        auto it = index_.find(e.get());
        return it == index_.end() ? nullptr : &entries_[it->second].second;
    }
    bool count(const Expr& e) const { return find(e) != nullptr; }
    const V& at(const Expr& e) const {
        const V* v = find(e);
        if (!v) throw std::out_of_range("NodeMemo::at: no entry");
        return *v;
    }
    void clear() {
        entries_.clear();
        index_.clear();
    }
    void emplace(const Expr& e, V v) {
        if (find(e)) return;
        if (entries_.empty()) entries_.reserve(16);
        entries_.emplace_back(e, std::move(v));
        if (!index_.empty()) {
            index_.emplace(e.get(), entries_.size() - 1);
        } else if (entries_.size() > kLinear) {
            for (size_t i = 0; i < entries_.size(); ++i) index_.emplace(entries_[i].first.get(), i);
        }
    }

private:
    static constexpr size_t kLinear = 24;
    std::vector<std::pair<Expr, V>> entries_;
    std::unordered_map<const Node*, size_t> index_;
};

inline void collect_gens(const Expr& root, Mode mode, ExprSet& gens) {
    NodeVisits seen;
    SmallVector<const Node*, 32> stack;
    stack.push_back(root.get());
    while (!stack.empty()) {
        const Node* n = stack.back();
        stack.pop_back();
        if (!seen.insert(n)) continue;
        switch (n->kind) {
            case Kind::Number:
                break;
            case Kind::Add:
                for (auto& t : static_cast<const AddNode*>(n)->terms) stack.push_back(t.get());
                break;
            case Kind::Mul:
                for (auto& f : static_cast<const MulNode*>(n)->factors) stack.push_back(f.get());
                break;
            case Kind::Pow: {
                auto& p = *static_cast<const PowNode*>(n);
                if (!is_integer_number(p.exp) || is_number(p.base)) {
                    gens.insert(Expr(n));  // radicals, symbolic and fractional powers are atoms
                } else if (mode == Mode::Laurent && p.base.kind() == Kind::Add &&
                           num_of(p.exp).is_negative_real()) {
                    gens.insert(pow(p.base, n->ctx->minus_one()));  // 1/(sum) is an atom
                } else {
                    stack.push_back(p.base.get());
                }
                break;
            }
            default:  // symbols, constants, calls
                gens.insert(Expr(n));
        }
    }
}

inline double binomial_estimate(double n, double k) {
    // C(n + k - 1, k), the number of monomials of degree k in n terms (upper bound).
    double r = 1;
    for (double i = 1; i <= k; ++i) {
        r = r * (n + i - 1) / i;
        if (r > 1e18) return 1e18;
    }
    return r;
}

inline void check_terms(double estimate, const Budget& b) {
    if (b.max_terms >= 0 && estimate > (double)b.max_terms)
        throw ExpansionBudgetExceeded("expansion would produce up to " + std::to_string((long long)estimate) +
                                      " terms, above the budget of " + std::to_string(b.max_terms));
}

// Every integer exponent anywhere in e (inside atoms too) fits a word. A depth-first walk over the inner nodes
// with reused per-thread buffers: the kernels call it on every operation, and building a post-order list with a
// hash set cost as much as converting a tiny polynomial.
inline void check_exponents_fit(const Expr& e) {
    auto inner = [](const Node* n) {
        Kind k = n->kind;
        return k == Kind::Call || k == Kind::Pow || k == Kind::Mul || k == Kind::Add;
    };
    if (!inner(e.get())) return;
    thread_local std::vector<const Node*> stack, seen;
    stack.clear();
    seen.clear();
    std::unordered_set<const Node*> more;   // beyond the first nodes; no allocation while empty
    auto first_visit = [&](const Node* n) {
        if (std::find(seen.begin(), seen.end(), n) != seen.end()) return false;
        if (seen.size() < 48) {
            seen.push_back(n);
            return true;
        }
        return more.insert(n).second;
    };
    auto push = [&](const Expr& k) {
        if (inner(k.get())) stack.push_back(k.get());
    };
    stack.push_back(e.get());
    while (!stack.empty()) {
        const Node* n = stack.back();
        stack.pop_back();
        if (!first_visit(n)) continue;
        switch (n->kind) {
            case Kind::Pow: {
                auto* p = static_cast<const PowNode*>(n);
                if (is_integer_number(p->exp) && !num_of(p->exp).fits_si())
                    throw ExpansionBudgetExceeded("integer exponent too large to expand");
                push(p->base);
                push(p->exp);
                break;
            }
            case Kind::Mul: for (const Expr& f : static_cast<const MulNode*>(n)->factors) push(f); break;
            case Kind::Add: for (const Expr& t : static_cast<const AddNode*>(n)->terms) push(t); break;
            case Kind::Call: for (const Expr& a : static_cast<const CallNode*>(n)->args) push(a); break;
            default: break;
        }
    }
}


}  // namespace wolfsymb::poly_detail

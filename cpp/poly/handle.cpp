#include "poly/handle.hpp"

#include "core/error.hpp"
#include "core/hash.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/mpoly.hpp"
#include "poly/poly.hpp"
#include "poly/rational.hpp"

namespace wolfsymb {

PolyRing::PolyRing(std::vector<Expr> gens, const std::string& order) : gens_(std::move(gens)) {
    if (gens_.empty()) throw UnsupportedDomainError("polynomial ring: no generators");
    for (const Expr& g : gens_)
        if (g.kind() != Kind::Symbol) throw UnsupportedDomainError("polynomial ring: generators must be symbols");
    ordering_t ord = order == "lex" ? ORD_LEX : order == "deglex" ? ORD_DEGLEX : ORD_DEGREVLEX;
    if (order != "lex" && order != "deglex" && order != "degrevlex" && order != "grevlex")
        throw UnsupportedDomainError("polynomial ring: unknown order '" + order + "'");
    fmpq_mpoly_ctx_init(ctx_, (slong)gens_.size(), ord);
}

PolyRing::~PolyRing() { fmpq_mpoly_ctx_clear(ctx_); }

Poly::Poly(std::shared_ptr<const PolyRing> R) : R_(std::move(R)) { fmpq_mpoly_init(p_, R_->ctx()); }
Poly::Poly(const Poly& o) : R_(o.R_) {
    fmpq_mpoly_init(p_, R_->ctx());
    fmpq_mpoly_set(p_, o.p_, R_->ctx());
}
Poly::Poly(Poly&& o) noexcept : R_(o.R_) {
    fmpq_mpoly_init(p_, R_->ctx());
    fmpq_mpoly_swap(p_, o.p_, R_->ctx());
}
Poly& Poly::operator=(const Poly& o) {
    if (this != &o) {
        check(o);
        fmpq_mpoly_set(p_, o.p_, R_->ctx());
    }
    return *this;
}
Poly::~Poly() { fmpq_mpoly_clear(p_, R_->ctx()); }

void Poly::check(const Poly& o) const {
    if (R_ != o.R_) throw UnsupportedDomainError("elements of different polynomial rings");
}

Poly Poly::from_expr(std::shared_ptr<const PolyRing> R, const Expr& e) {
    Poly out(R);
    const size_t n = R->gens().size();
    std::vector<ulong> ex(n);
    for (auto& [k, c] : coefficients(e, R->gens())) {
        if (!is_number(c) || !num_of(c).is_real())
            throw UnsupportedDomainError("polynomial ring: " + print_text(e, "surface") + " is not a polynomial over Q in the generators");
        for (size_t i = 0; i < n; ++i) {
            if (k[i] < 0) throw UnsupportedDomainError("polynomial ring: negative power of a generator");
            ex[i] = (ulong)k[i];
        }
        fmpq_mpoly_push_term_fmpq_ui(out.p_, num_of(c).re(), ex.data(), R->ctx());
    }
    fmpq_mpoly_sort_terms(out.p_, R->ctx());
    fmpq_mpoly_combine_like_terms(out.p_, R->ctx());
    return out;
}

Poly Poly::generator(std::shared_ptr<const PolyRing> R, size_t i) {
    Poly out(R);
    fmpq_mpoly_gen(out.p_, (slong)i, R->ctx());
    return out;
}

Poly Poly::constant(std::shared_ptr<const PolyRing> R, const Num& c) {
    if (!c.is_real()) throw UnsupportedDomainError("polynomial ring: coefficients must be rational");
    Poly out(R);
    fmpq_mpoly_set_fmpq(out.p_, c.re(), R->ctx());
    return out;
}

Poly Poly::add(const Poly& o) const {
    check(o);
    Poly r(R_);
    fmpq_mpoly_add(r.p_, p_, o.p_, R_->ctx());
    return r;
}
Poly Poly::sub(const Poly& o) const {
    check(o);
    Poly r(R_);
    fmpq_mpoly_sub(r.p_, p_, o.p_, R_->ctx());
    return r;
}
Poly Poly::mul(const Poly& o) const {
    check(o);
    Poly r(R_);
    fmpq_mpoly_mul(r.p_, p_, o.p_, R_->ctx());
    return r;
}
Poly Poly::neg() const {
    Poly r(R_);
    fmpq_mpoly_neg(r.p_, p_, R_->ctx());
    return r;
}
Poly Poly::pow(unsigned long k) const {
    Poly r(R_);
    if (!fmpq_mpoly_pow_ui(r.p_, p_, k, R_->ctx())) throw ExpansionBudgetExceeded("polynomial power too large");
    return r;
}
bool Poly::equal(const Poly& o) const { return R_ == o.R_ && fmpq_mpoly_equal(p_, o.p_, R_->ctx()); }
bool Poly::is_zero() const { return fmpq_mpoly_is_zero(p_, R_->ctx()); }
long Poly::length() const { return (long)fmpq_mpoly_length(p_, R_->ctx()); }
long Poly::degree(size_t i) const {
    if (is_zero()) return -1;
    return (long)fmpq_mpoly_degree_si(p_, (slong)i, R_->ctx());
}
long Poly::total_degree() const {
    if (is_zero()) return -1;
    return (long)fmpq_mpoly_total_degree_si(p_, R_->ctx());
}

uint64_t Poly::hash() const {
    // From the canonical term list (exponents and coefficients), independent of addresses.
    const size_t n = R_->gens().size();
    std::vector<ulong> ex(n);
    uint64_t h = 0x9e3779b97f4a7c15ull;
    fmpq_t c;
    fmpq_init(c);
    for (slong t = 0; t < fmpq_mpoly_length(p_, R_->ctx()); ++t) {
        fmpq_mpoly_get_term_exp_ui(ex.data(), p_, t, R_->ctx());
        fmpq_mpoly_get_term_coeff_fmpq(c, p_, t, R_->ctx());
        for (ulong e : ex) h = (h ^ e) * 0x100000001b3ull;
        h = (h ^ fmpz_get_ui(fmpq_numref(c)) ^ ((uint64_t)fmpz_sgn(fmpq_numref(c)) << 63)) * 0x100000001b3ull;
        h = (h ^ fmpz_get_ui(fmpq_denref(c))) * 0x100000001b3ull;
    }
    fmpq_clear(c);
    return h;
}

Expr Poly::to_expr() const {
    poly_detail::Space s(R_->ectx(), R_->gens());
    const size_t n = R_->gens().size();
    std::vector<ulong> ex(n), e(s.nv(), 0);
    fmpq_t c;
    fmpq_init(c);
    poly_detail::TermSink sink(s.ctx());
    sink.reserve((size_t)fmpq_mpoly_length(p_, R_->ctx()));
    for (slong t = 0; t < fmpq_mpoly_length(p_, R_->ctx()); ++t) {
        fmpq_mpoly_get_term_exp_ui(ex.data(), p_, t, R_->ctx());
        fmpq_mpoly_get_term_coeff_fmpq(c, p_, t, R_->ctx());
        for (size_t i = 0; i < n; ++i) e[i] = ex[i];
        sink.add(c, e.data());
    }
    fmpq_clear(c);
    return s.to_expr(sink.finish());
}

}  // namespace wolfsymb

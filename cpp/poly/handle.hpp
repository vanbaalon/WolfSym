// Native polynomial handles (audit A6): an element of Q[x_1..x_n] that owns a FLINT
// fmpq_mpoly and converts to the expression DAG only on request, so ring arithmetic does
// not rebuild and re-expand expressions after every operation.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include <flint/fmpq_mpoly.h>

#include "expr/expr.hpp"

namespace wolfsymb {

class PolyRing {
public:
    PolyRing(std::vector<Expr> gens, const std::string& order);  // order: lex | deglex | degrevlex
    ~PolyRing();
    PolyRing(const PolyRing&) = delete;
    PolyRing& operator=(const PolyRing&) = delete;
    const std::vector<Expr>& gens() const { return gens_; }
    const fmpq_mpoly_ctx_struct* ctx() const { return ctx_; }
    Context* ectx() const { return gens_[0].ctx(); }

private:
    std::vector<Expr> gens_;
    fmpq_mpoly_ctx_t ctx_;
};

class Poly {
public:
    explicit Poly(std::shared_ptr<const PolyRing> R);
    Poly(const Poly& o);
    Poly(Poly&& o) noexcept;
    Poly& operator=(const Poly& o);
    ~Poly();

    // An expression polynomial in the generators with rational coefficients (else throws).
    static Poly from_expr(std::shared_ptr<const PolyRing> R, const Expr& e);
    static Poly generator(std::shared_ptr<const PolyRing> R, size_t i);
    static Poly constant(std::shared_ptr<const PolyRing> R, const Num& c);

    Poly add(const Poly& o) const;
    Poly sub(const Poly& o) const;
    Poly mul(const Poly& o) const;
    Poly neg() const;
    Poly pow(unsigned long k) const;
    bool equal(const Poly& o) const;
    uint64_t hash() const;
    long degree(size_t i) const;      // -1 for zero
    long total_degree() const;        // -1 for zero
    long length() const;
    bool is_zero() const;
    Expr to_expr() const;
    const std::shared_ptr<const PolyRing>& ring() const { return R_; }

private:
    void check(const Poly& o) const;
    std::shared_ptr<const PolyRing> R_;
    fmpq_mpoly_t p_;
};

}  // namespace wolfsymb
